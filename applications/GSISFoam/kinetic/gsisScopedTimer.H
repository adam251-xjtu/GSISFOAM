#ifndef gsisScopedTimer_H
#define gsisScopedTimer_H

#include <chrono>

namespace Foam
{

class gsisScopedTimer
{
    bool enabled_;
    double& total_;
    std::chrono::steady_clock::time_point start_;

public:
    gsisScopedTimer(const bool enabled, double& total)
    :
        enabled_(enabled),
        total_(total)
    {
        if (enabled_) start_ = std::chrono::steady_clock::now();
    }

    void stop()
    {
        if (enabled_)
        {
            total_ += std::chrono::duration<double>
                (std::chrono::steady_clock::now()-start_).count();
            enabled_ = false;
        }
    }

    ~gsisScopedTimer() { stop(); }
};

}

#endif
