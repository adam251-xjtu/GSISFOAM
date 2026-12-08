#ifndef dvmFft_H
#define dvmFft_H

#include "complexFields.H"
#include <fftw3.h>
#include <memory>

namespace Foam
{

// Unshifted FFTW transforms, neither direction normalized. Plans are reused
// across calls and threads via FFTW3's thread-safe new-array execute interface
// (fftw_execute_dft) with per-thread aligned scratch buffers.
class dvmFft
{
    struct threadBuffer
    {
        label capacity = 0;
        fftw_complex* data = nullptr;

        ~threadBuffer()
        {
            if (data) fftw_free(data);
        }

        fftw_complex* ensure(const label n)
        {
            if (capacity < n)
            {
                if (data) fftw_free(data);
                data = fftw_alloc_complex(n);
                capacity = data ? n : 0;
            }
            return data;
        }
    };

    label size_ = 0;
    fftw_complex* planBuf_ = nullptr;
    fftw_plan forward_ = nullptr;
    fftw_plan reverse_ = nullptr;

    void clear()
    {
        if (forward_) fftw_destroy_plan(forward_);
        if (reverse_) fftw_destroy_plan(reverse_);
        if (planBuf_) fftw_free(planBuf_);
        forward_ = nullptr;
        reverse_ = nullptr;
        planBuf_ = nullptr;
    }

public:
    dvmFft() = default;
    dvmFft(const dvmFft&) = delete;
    void operator=(const dvmFft&) = delete;
    ~dvmFft() { clear(); }

    void reset(const label n)
    {
        clear();
        size_ = n*n*n;
        planBuf_ = fftw_alloc_complex(size_);
        if (!planBuf_)
        {
            FatalErrorInFunction << "Cannot allocate FFT workspace."
                << exit(FatalError);
        }
        forward_ = fftw_plan_dft_3d
        (
            n, n, n, planBuf_, planBuf_, FFTW_FORWARD, FFTW_ESTIMATE
        );
        reverse_ = fftw_plan_dft_3d
        (
            n, n, n, planBuf_, planBuf_, FFTW_BACKWARD, FFTW_ESTIMATE
        );
        if (!forward_ || !reverse_)
        {
            FatalErrorInFunction << "Cannot construct FFT plans."
                << exit(FatalError);
        }
    }

    void transform(complexField& values, const bool reverse = false) const
    {
        if (values.size() != size_)
        {
            FatalErrorInFunction << "FFT field size mismatch."
                << exit(FatalError);
        }
        thread_local threadBuffer tlBuf;
        fftw_complex* buf = tlBuf.ensure(size_);
        if (!buf)
        {
            FatalErrorInFunction << "Cannot allocate thread-local FFT workspace."
                << exit(FatalError);
        }
        forAll(values, i)
        {
            buf[i][0] = values[i].real();
            buf[i][1] = values[i].imag();
        }
        fftw_execute_dft(reverse ? reverse_ : forward_, buf, buf);
        forAll(values, i)
        {
            values[i] = complex(buf[i][0], buf[i][1]);
        }
    }
};

}
#endif
