// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef gsisThreadPool_H
#define gsisThreadPool_H

#include "label.H"
#include "Pstream.H"
#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>

namespace Foam
{

// Persistent C++17 dynamic work-stealing thread pool for hybrid parallelism:
// physical-space MPI across ranks (P_x) x dynamic threads within each rank (N_t)
// across discrete velocities, velocity stencils, spatial cell tiles, and mesh faces.
// All MPI calls remain strictly on the main thread (MPI_THREAD_FUNNELED safe).
// Uses per-worker cache-line-aligned slots with selective wakeup (only waking as
// many workers as available chunks) and Dekker-verified spin-then-park barriers.
class gsisThreadPool
{
    struct alignas(64) WorkerSlot
    {
        std::atomic<uint64_t> gen{0};
        std::atomic<bool> sleeping{false};
        std::atomic<bool> stop{false};
        std::mutex mtx;
        std::condition_variable cv;
    };

    std::vector<std::unique_ptr<WorkerSlot>> slots_;
    std::vector<std::thread> workers_;
    std::mutex doneMutex_;
    std::condition_variable cvDone_;
    std::mutex excMutex_;
    std::exception_ptr firstException_ = nullptr;

    std::atomic<label> cursor_{0};
    std::atomic<label> remaining_{0};
    std::atomic<bool> mainWaiting_{false};

    label taskEnd_ = 0;
    label taskGrain_ = 1;
    void (*taskTrampoline_)(void*, label, label, label) = nullptr;
    void* taskCtx_ = nullptr;

    bool inParallel_ = false;
    label nThreads_ = 1;
    bool envOverride_ = false;

    static inline void cpuRelax() noexcept
    {
        #if defined(__aarch64__) || defined(__arm64__)
        asm volatile("yield" ::: "memory");
        #elif defined(__x86_64__) || defined(_M_X64)
        asm volatile("pause" ::: "memory");
        #endif
    }

    void workerLoop(const label tid, WorkerSlot* slot)
    {
        uint64_t seenGen = 0;
        while (true)
        {
            uint64_t gen = slot->gen.load(std::memory_order_acquire);
            if (gen == seenGen)
            {
                for (int spin = 0; spin < 4096; ++spin)
                {
                    cpuRelax();
                    gen = slot->gen.load(std::memory_order_acquire);
                    if (gen != seenGen) break;
                }
            }
            if (gen == seenGen)
            {
                std::unique_lock<std::mutex> lock(slot->mtx);
                slot->sleeping.store(true, std::memory_order_seq_cst);
                slot->cv.wait
                (
                    lock,
                    [&]()
                    {
                        return slot->stop.load(std::memory_order_seq_cst)
                            || slot->gen.load(std::memory_order_seq_cst) != seenGen;
                    }
                );
                slot->sleeping.store(false, std::memory_order_relaxed);
                if (slot->stop.load(std::memory_order_acquire)) return;
                gen = slot->gen.load(std::memory_order_acquire);
            }
            if (slot->stop.load(std::memory_order_acquire)) return;
            seenGen = gen;

            try
            {
                const label end = taskEnd_;
                const label grain = taskGrain_;
                auto fn = taskTrampoline_;
                void* ctx = taskCtx_;
                while (true)
                {
                    const label a = cursor_.fetch_add(grain, std::memory_order_relaxed);
                    if (a >= end) break;
                    const label b = a + grain < end ? a + grain : end;
                    fn(ctx, tid, a, b);
                }
            }
            catch (...)
            {
                std::lock_guard<std::mutex> lock(excMutex_);
                if (!firstException_) firstException_ = std::current_exception();
            }

            if (remaining_.fetch_sub(1, std::memory_order_seq_cst) == 1)
            {
                if (mainWaiting_.load(std::memory_order_seq_cst))
                {
                    std::lock_guard<std::mutex> lock(doneMutex_);
                    cvDone_.notify_one();
                }
            }
        }
    }

    void shutdownWorkers()
    {
        if (workers_.empty()) return;
        for (auto& slotPtr : slots_)
        {
            WorkerSlot& slot = *slotPtr;
            slot.stop.store(true, std::memory_order_seq_cst);
            slot.gen.fetch_add(1, std::memory_order_seq_cst);
            std::lock_guard<std::mutex> lock(slot.mtx);
            slot.cv.notify_one();
        }
        for (auto& w : workers_)
        {
            if (w.joinable()) w.join();
        }
        workers_.clear();
        slots_.clear();
        nThreads_ = 1;
    }

    void spawnWorkers(const label count)
    {
        const label target = count > 1 ? count : 1;
        if (target == nThreads_ && static_cast<label>(workers_.size()) == target - 1)
        {
            return;
        }
        shutdownWorkers();
        nThreads_ = target;
        if (target > 1)
        {
            slots_.reserve(target - 1);
            workers_.reserve(target - 1);
            for (label tid = 1; tid < target; ++tid)
            {
                slots_.emplace_back(new WorkerSlot());
                WorkerSlot* slot = slots_.back().get();
                workers_.emplace_back([this, tid, slot]() { workerLoop(tid, slot); });
            }
        }
    }

    static label autoThreadCount()
    {
        const unsigned hw = std::thread::hardware_concurrency();
        const label total = hw > 0 ? static_cast<label>(hw) : 1;
        const label procs = max(Pstream::nProcs(), label(1));
        return max(total/procs, label(1));
    }

    gsisThreadPool()
    {
        const char* env = std::getenv("GSIS_THREADS");
        if (env && env[0] != '\0')
        {
            envOverride_ = true;
            if (std::strcmp(env, "auto") == 0 || std::strcmp(env, "0") == 0)
            {
                spawnWorkers(autoThreadCount());
            }
            else
            {
                const label n = std::atoi(env);
                spawnWorkers(n > 0 ? n : 1);
            }
        }
    }

public:
    gsisThreadPool(const gsisThreadPool&) = delete;
    void operator=(const gsisThreadPool&) = delete;

    ~gsisThreadPool()
    {
        shutdownWorkers();
    }

    static gsisThreadPool& instance()
    {
        static gsisThreadPool pool;
        return pool;
    }

    // Configure thread count from solver dictionary unless GSIS_THREADS env var
    // explicitly overrides it. Pass 0 for automatic hardware_concurrency/nProcs.
    void configure(const label requested)
    {
        if (envOverride_ || inParallel_) return;
        const label target = requested <= 0 ? autoThreadCount() : requested;
        spawnWorkers(target);
    }

    label nThreads() const noexcept
    {
        return nThreads_;
    }

    template<class Func>
    void parallelFor(const label begin, const label end, const label grain, Func&& fn)
    {
        if (end <= begin) return;
        const label effGrain = grain > 0 ? grain : 1;
        const label count = end - begin;
        if (nThreads_ <= 1 || inParallel_ || count <= effGrain)
        {
            fn(label(0), begin, end);
            return;
        }

        const label nChunks = (count + effGrain - 1)/effGrain;
        const label activeWorkers = min(nThreads_ - 1, nChunks - 1);
        if (activeWorkers <= 0)
        {
            fn(label(0), begin, end);
            return;
        }

        using FnType = typename std::remove_reference<Func>::type;
        inParallel_ = true;
        firstException_ = nullptr;
        taskEnd_ = end;
        taskGrain_ = effGrain;
        taskCtx_ = const_cast<void*>(static_cast<const void*>(&fn));
        taskTrampoline_ = [](void* ctx, label tid, label a, label b)
        {
            (*static_cast<FnType*>(ctx))(tid, a, b);
        };
        cursor_.store(begin, std::memory_order_relaxed);
        remaining_.store(activeWorkers, std::memory_order_release);

        for (label w = 0; w < activeWorkers; ++w)
        {
            WorkerSlot& slot = *slots_[w];
            slot.gen.fetch_add(1, std::memory_order_seq_cst);
            if (slot.sleeping.load(std::memory_order_seq_cst))
            {
                std::lock_guard<std::mutex> lock(slot.mtx);
                slot.cv.notify_one();
            }
        }

        // Main thread participates as tid = 0
        try
        {
            while (true)
            {
                const label a = cursor_.fetch_add(effGrain, std::memory_order_relaxed);
                if (a >= end) break;
                const label b = a + effGrain < end ? a + effGrain : end;
                fn(label(0), a, b);
            }
        }
        catch (...)
        {
            std::lock_guard<std::mutex> lock(excMutex_);
            if (!firstException_) firstException_ = std::current_exception();
        }

        if (remaining_.load(std::memory_order_acquire) != 0)
        {
            for (int spin = 0; spin < 4096; ++spin)
            {
                if (remaining_.load(std::memory_order_acquire) == 0) break;
                cpuRelax();
            }
            if (remaining_.load(std::memory_order_acquire) != 0)
            {
                std::unique_lock<std::mutex> lock(doneMutex_);
                mainWaiting_.store(true, std::memory_order_seq_cst);
                cvDone_.wait
                (
                    lock,
                    [&]()
                    {
                        return remaining_.load(std::memory_order_seq_cst) == 0;
                    }
                );
                mainWaiting_.store(false, std::memory_order_relaxed);
            }
        }

        taskTrampoline_ = nullptr;
        taskCtx_ = nullptr;
        inParallel_ = false;

        if (firstException_)
        {
            std::exception_ptr ex = firstException_;
            firstException_ = nullptr;
            std::rethrow_exception(ex);
        }
    }
};

}

#endif
