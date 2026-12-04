#ifndef dvmFft_H
#define dvmFft_H

#include "complexFields.H"
#include <fftw3.h>

namespace Foam
{

// Unshifted FFTW transforms, neither direction normalized. Plans are reused.
class dvmFft
{
    label size_ = 0;
    fftw_complex* buffer_ = nullptr;
    fftw_plan forward_ = nullptr;
    fftw_plan reverse_ = nullptr;

    void clear()
    {
        if (forward_) fftw_destroy_plan(forward_);
        if (reverse_) fftw_destroy_plan(reverse_);
        if (buffer_) fftw_free(buffer_);
        forward_ = nullptr;
        reverse_ = nullptr;
        buffer_ = nullptr;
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
        buffer_ = fftw_alloc_complex(size_);
        if (!buffer_)
        {
            FatalErrorInFunction << "Cannot allocate FFT workspace."
                << exit(FatalError);
        }
        forward_ = fftw_plan_dft_3d
        (
            n, n, n, buffer_, buffer_, FFTW_FORWARD, FFTW_ESTIMATE
        );
        reverse_ = fftw_plan_dft_3d
        (
            n, n, n, buffer_, buffer_, FFTW_BACKWARD, FFTW_ESTIMATE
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
        forAll(values, i)
        {
            buffer_[i][0] = values[i].real();
            buffer_[i][1] = values[i].imag();
        }
        fftw_execute(reverse ? reverse_ : forward_);
        forAll(values, i)
        {
            values[i] = complex(buffer_[i][0], buffer_[i][1]);
        }
    }
};

}
#endif
