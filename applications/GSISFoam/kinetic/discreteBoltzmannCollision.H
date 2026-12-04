#ifndef discreteBoltzmannCollision_H
#define discreteBoltzmannCollision_H

#include "fvCFD.H"
#include "DynamicList.H"
#include "Map.H"
#include "dvmFft.H"
#include "mathematicalConstants.H"
#include <cmath>

namespace Foam
{

// Shared velocity quadrature and full collision kernels for DVM and LBE.
// Sources use the distribution's velocity ordering. Conservation is defined
// by weighted sums against 1, xi_x, xi_y, xi_z and |xi|^2.
class discreteBoltzmannCollision
{
protected:
    struct collisionPairState
    {
        label first;
        label second;
        scalar energy;

        collisionPairState()
        :
            first(-1),
            second(-1),
            energy(0)
        {}

        collisionPairState
        (
            const label firstVelocity,
            const label secondVelocity,
            const scalar pairEnergy
        )
        :
            first(firstVelocity),
            second(secondVelocity),
            energy(pairEnergy)
        {}
    };

    List<vector> xi_;
    PtrList<dimensionedScalar> weights_;
    word collisionOperator_ = "fastSpectral";
    scalar collisionScale_ = 1;
    scalar collisionExponent_ = 0;
    label nXiPerDim_ = 0;
    label tcheremissineAngularSamples_ = 4;
    label tcheremissinePairStride_ = 1;
    scalar minimumCollisionProduct_ = 1e-290;
    label fastSpectralAngularResolution_ = 5;
    label fastSpectralRadialResolution_ = 64;
    label fastSpectralPaddingFactor_ = 2;
    scalar fastSpectralCutoffRadius_ = 6;
    scalar fastSpectralKnPrime_ = 1;
    scalar fastSpectralAlpha_ = 1;
    scalar fastSpectralGamma_ = 0;
    label spectralPaddedN_ = 0;
    Switch fastSpectralZeroPadding_ = true;
    Switch fastSpectralConservationCorrection_ = true;
    List<DynamicList<collisionPairState>> collisionPairGroups_;
    List<vector> spectralDirections_;
    scalarList spectralDirectionWeights_;
    List<scalarField> spectralPhi_;
    List<scalarField> spectralPsi_;
    scalarField spectralLoss_;
    dvmFft velocityFft_;
    dvmFft convolutionFft_;
    complexField referenceSpectrum_;
    Switch cacheLinearizedCollision_ = true;
    List<complexField> referenceConvolution_;
    labelList linearRowOffsets_;
    labelList linearColumns_;
    scalarField linearValues_;

    scalar maxDiscreteVelocityMagnitude() const
    {
        scalar maxXi = 0.0;

        forAll(xi_, dv)
        {
            maxXi = max(maxXi, mag(xi_[dv]));
        }

        return maxXi;
    }

    bool solveMomentSystem5
    (
        const scalar A[5][5],
        const scalar b[5],
        scalar x[5]
    ) const
    {
        scalar M[5][6];

        for (label row = 0; row < 5; ++row)
        {
            for (label col = 0; col < 5; ++col)
            {
                M[row][col] = A[row][col];
            }

            M[row][5] = b[row];
            x[row] = 0.0;
        }

        for (label col = 0; col < 5; ++col)
        {
            label pivot = col;
            scalar pivotMag = Foam::mag(M[col][col]);

            for (label row = col + 1; row < 5; ++row)
            {
                const scalar rowMag = Foam::mag(M[row][col]);

                if (rowMag > pivotMag)
                {
                    pivot = row;
                    pivotMag = rowMag;
                }
            }

            if (pivotMag < SMALL)
            {
                return false;
            }

            if (pivot != col)
            {
                for (label j = col; j < 6; ++j)
                {
                    const scalar oldValue = M[col][j];
                    M[col][j] = M[pivot][j];
                    M[pivot][j] = oldValue;
                }
            }

            const scalar pivotValue = M[col][col];

            for (label j = col; j < 6; ++j)
            {
                M[col][j] /= pivotValue;
            }

            for (label row = 0; row < 5; ++row)
            {
                if (row == col)
                {
                    continue;
                }

                const scalar factor = M[row][col];

                for (label j = col; j < 6; ++j)
                {
                    M[row][j] -= factor*M[col][j];
                }
            }
        }

        for (label row = 0; row < 5; ++row)
        {
            x[row] = M[row][5];
        }

        return true;
    }

    label pairGroupIndex(const label first, const label second) const
    {
        const label n = nXiPerDim_;
        const label sumN = 2*n - 1;
        const label firstI = first/(n*n);
        const label firstJ = (first/n)%n;
        const label firstK = first%n;
        const label secondI = second/(n*n);
        const label secondJ = (second/n)%n;
        const label secondK = second%n;

        return
            ((firstI + secondI)*sumN + firstJ + secondJ)*sumN
          + firstK + secondK;
    }

    // Equal index sums identify pairs with equal total momentum on this grid.
    // Energy compatibility is imposed separately during post-collision projection.
    void buildCollisionPairGroups()
    {
        const label sumN = 2*nXiPerDim_ - 1;
        collisionPairGroups_.setSize(sumN*sumN*sumN);

        forAll(xi_, first)
        {
            for (label second = first; second < xi_.size(); ++second)
            {
                collisionPairGroups_[pairGroupIndex(first, second)].append
                (
                    collisionPairState
                    (
                        first,
                        second,
                        magSqr(xi_[first]) + magSqr(xi_[second])
                    )
                );
            }
        }
    }

    // Choose an exact-energy pair or interpolate between energy-bracketing
    // pairs within the same momentum group. Never mix momentum groups.
    bool projectPostCollisionPair
    (
        const label groupi,
        const vector& postFirst,
        const vector& postSecond,
        const scalar targetEnergy,
        collisionPairState& lower,
        collisionPairState& upper,
        scalar& interpolation
    ) const
    {
        const DynamicList<collisionPairState>& candidates =
            collisionPairGroups_[groupi];

        bool foundLower = false;
        bool foundUpper = false;
        scalar lowerDistance = GREAT;
        scalar upperDistance = GREAT;
        scalar exactDistance = GREAT;
        bool foundExact = false;
        collisionPairState nearestExact;
        const scalar tolerance = 100.0*SMALL*(mag(targetEnergy) + 1.0);

        forAll(candidates, candidatei)
        {
            const collisionPairState& candidate = candidates[candidatei];
            const scalar delta = candidate.energy - targetEnergy;
            const scalar distance = min
            (
                magSqr(xi_[candidate.first] - postFirst)
              + magSqr(xi_[candidate.second] - postSecond),
                magSqr(xi_[candidate.second] - postFirst)
              + magSqr(xi_[candidate.first] - postSecond)
            );

            if (mag(delta) <= tolerance && distance < exactDistance)
            {
                nearestExact = candidate;
                exactDistance = distance;
                foundExact = true;
            }

            if (delta < -tolerance && distance < lowerDistance)
            {
                lower = candidate;
                lowerDistance = distance;
                foundLower = true;
            }

            if (delta > tolerance && distance < upperDistance)
            {
                upper = candidate;
                upperDistance = distance;
                foundUpper = true;
            }
        }

        // Use a local bracketing pair when closer than an exact-energy pair.
        // An exact-energy candidate always exists (the incoming pair).
        if (foundExact)
        {
            if
            (
                !foundLower || !foundUpper
             || exactDistance <= max(lowerDistance, upperDistance)
            )
            {
                lower = nearestExact;
                upper = nearestExact;
                interpolation = 0.0;
                return true;
            }
        }

        if (!foundLower || !foundUpper)
        {
            return false;
        }

        interpolation =
            (targetEnergy - lower.energy)/(upper.energy - lower.energy);

        return interpolation >= 0.0 && interpolation <= 1.0;
    }

    // With no perturbation, evaluate the nonlinear pair collision integral.
    // With a perturbation, differentiate each distribution product at the
    // reference; optional sparse rows cache that same linearized operator.
    scalarField tcheremissineCollision
    (
        const scalarList& distribution,
        const scalarList* perturbation = nullptr,
        List<Map<scalar>>* jacobian = nullptr
    ) const
    {
        scalarField source(xi_.size(), 0.0);
        const label nTheta = tcheremissineAngularSamples_;
        const label nPhi = 2*nTheta;
        const scalar dOmega =
            4.0*constant::mathematical::pi/(nTheta*nPhi);
        const scalar pairSamplingWeight =
            scalar(tcheremissinePairStride_);

        forAll(xi_, first)
        {
            for (label second = first; second < xi_.size(); ++second)
            {
                const label pairOrdinal =
                    first*xi_.size() + second;

                if (pairOrdinal % tcheremissinePairStride_)
                {
                    continue;
                }

                const scalar fFirst = distribution[first];
                const scalar fSecond = distribution[second];
                const scalar preProduct = perturbation
                  ? fFirst*(*perturbation)[second]
                   +fSecond*(*perturbation)[first]
                  : fFirst*fSecond;
                const vector relative = xi_[first] - xi_[second];
                const scalar relativeMagnitude = mag(relative);

                if
                (
                    relativeMagnitude <= VSMALL
                 || collisionScale_ == 0.0
                )
                {
                    continue;
                }

                const vector relativeHat = relative/relativeMagnitude;
                vector referenceAxis(1, 0, 0);

                if (mag(relativeHat.x()) > 0.8)
                {
                    referenceAxis = vector(0, 1, 0);
                }

                const vector tangent1 =
                    (relativeHat ^ referenceAxis)
                   /(mag(relativeHat ^ referenceAxis) + VSMALL);
                const vector tangent2 = relativeHat ^ tangent1;
                const vector centre = 0.5*(xi_[first] + xi_[second]);
                const scalar kernel =
                    collisionScale_
                   *Foam::pow(relativeMagnitude, collisionExponent_);
                const scalar pairMultiplicity =
                    first == second ? 1.0 : 2.0;
                const scalar pairWeight =
                    pairSamplingWeight
                   *pairMultiplicity
                   *weights_[first].value()
                   *weights_[second].value();

                const label groupi = pairGroupIndex(first, second);

                for (label thetaIndex = 0; thetaIndex < nTheta; ++thetaIndex)
                {
                    const scalar mu =
                        1.0 - 2.0*(thetaIndex + 0.5)/nTheta;
                    const scalar sinTheta =
                        Foam::sqrt(max(1.0 - sqr(mu), 0.0));

                    for (label phiIndex = 0; phiIndex < nPhi; ++phiIndex)
                    {
                        const scalar phi =
                            constant::mathematical::twoPi
                           *(phiIndex + 0.5)/nPhi;
                        const vector outgoingDirection =
                            mu*relativeHat
                          + sinTheta
                           *(
                                Foam::cos(phi)*tangent1
                              + Foam::sin(phi)*tangent2
                            );
                        const vector postFirst =
                            centre + 0.5*relativeMagnitude*outgoingDirection;
                        const vector postSecond =
                            centre - 0.5*relativeMagnitude*outgoingDirection;
                        const scalar postEnergy =
                            magSqr(postFirst) + magSqr(postSecond);

                        collisionPairState lower;
                        collisionPairState upper;
                        scalar interpolation = 0.0;

                        if
                        (
                            !projectPostCollisionPair
                            (
                                groupi,
                                postFirst,
                                postSecond,
                                postEnergy,
                                lower,
                                upper,
                                interpolation
                            )
                        )
                        {
                            continue;
                        }

                        const scalar productLower =
                            max
                            (
                                distribution[lower.first]
                               *distribution[lower.second],
                                minimumCollisionProduct_
                            );
                        const scalar productUpper =
                            max
                            (
                                distribution[upper.first]
                               *distribution[upper.second],
                                minimumCollisionProduct_
                            );
                        scalar postProduct =
                            Foam::exp
                            (
                                (1.0 - interpolation)*Foam::log(productLower)
                              + interpolation*Foam::log(productUpper)
                            );
                        if (jacobian)
                        {
                            // Assemble the fixed-reference Jacobian once. Each
                            // collision contributes at most six rows/columns.
                            const label ids[6] =
                            {
                                first, second, lower.first, lower.second,
                                upper.first, upper.second
                            };
                            const scalar lo = 1-interpolation, hi = interpolation;
                            const scalar lowerActive =
                                distribution[lower.first]*distribution[lower.second]
                                > minimumCollisionProduct_ ? lo : 0;
                            const scalar upperActive =
                                distribution[upper.first]*distribution[upper.second]
                                > minimumCollisionProduct_ ? hi : 0;
                            const scalar coefficients[6] =
                            {
                                -fSecond, -fFirst,
                                postProduct*lowerActive/distribution[lower.first],
                                postProduct*lowerActive/distribution[lower.second],
                                postProduct*upperActive/distribution[upper.first],
                                postProduct*upperActive/distribution[upper.second]
                            };
                            const scalar signs[6] = {1, 1, -lo, -lo, -hi, -hi};
                            const scalar scale = 0.25*kernel*pairWeight*dOmega;
                            for (label row=0; row<6; ++row)
                            {
                                if (signs[row] == 0) continue;
                                auto& entries = (*jacobian)[ids[row]];
                                const scalar rowScale = scale*signs[row]
                                    /weights_[ids[row]].value();
                                for (label col=0; col<6; ++col)
                                {
                                    const scalar value = rowScale*coefficients[col];
                                    if (value == 0) continue;
                                    auto iter = entries.find(ids[col]);
                                    if (iter == entries.end()) entries.insert(ids[col], value);
                                    else iter() += value;
                                }
                            }
                            continue;
                        }
                        if (perturbation)
                        {
                            // Derivative of the log-interpolated pair product
                            // at M0, including the existing product floor.
                            const auto logDerivative =
                                [&](const collisionPairState& pair)
                            {
                                const scalar a = distribution[pair.first];
                                const scalar b = distribution[pair.second];
                                return a*b > minimumCollisionProduct_
                                  ? (*perturbation)[pair.first]/a
                                   +(*perturbation)[pair.second]/b
                                  : scalar(0);
                            };
                            postProduct *=
                                (1-interpolation)*logDerivative(lower)
                              + interpolation*logDerivative(upper);
                        }
                        const scalar strength =
                            0.25
                           *kernel
                           *pairWeight
                           *dOmega
                           *(postProduct - preProduct);

                        source[first] +=
                            strength/weights_[first].value();
                        source[second] +=
                            strength/weights_[second].value();

                        const scalar lowerWeight = 1.0 - interpolation;
                        source[lower.first] -=
                            lowerWeight*strength
                           /weights_[lower.first].value();
                        source[lower.second] -=
                            lowerWeight*strength
                           /weights_[lower.second].value();

                        if (interpolation > 0.0)
                        {
                            source[upper.first] -=
                                interpolation*strength
                               /weights_[upper.first].value();
                            source[upper.second] -=
                                interpolation*strength
                               /weights_[upper.second].value();
                        }
                    }
                }
            }
        }

        return source;
    }

    scalar radialKernelPhi
    (
        const scalar exponent,
        const scalar argument
    ) const
    {
        const scalar dr =
            fastSpectralCutoffRadius_/fastSpectralRadialResolution_;
        scalar integral = 0.0;

        for
        (
            label radialIndex = 0;
            radialIndex < fastSpectralRadialResolution_;
            ++radialIndex
        )
        {
            const scalar radius = (radialIndex + 0.5)*dr;
            integral +=
                Foam::pow(radius, exponent)
               *Foam::cos(radius*argument);
        }

        return 2.0*dr*integral;
    }

    scalar radialKernelPsi(const scalar argument) const
    {
        const scalar dr =
            fastSpectralCutoffRadius_/fastSpectralRadialResolution_;
        scalar integral = 0.0;

        for
        (
            label radialIndex = 0;
            radialIndex < fastSpectralRadialResolution_;
            ++radialIndex
        )
        {
            const scalar radius = (radialIndex + 0.5)*dr;
            integral +=
                Foam::pow(radius, 1.0 - fastSpectralGamma_)
               *::j0(radius*argument);
        }

        return constant::mathematical::twoPi*dr*integral;
    }

    void buildFastSpectralWeights(const dictionary& properties)
    {
        if (nXiPerDim_ < 2)
        {
            FatalIOErrorInFunction(properties)
                << "fastSpectral requires at least two points per velocity "
                << "direction." << exit(FatalIOError);
        }

        if
        (
            fastSpectralAngularResolution_ < 2
         || fastSpectralRadialResolution_ < 2
         || fastSpectralCutoffRadius_ <= 0
         || fastSpectralKnPrime_ <= 0
         || fastSpectralAlpha_ + fastSpectralGamma_ <= -1
         || fastSpectralGamma_ >= 2
        )
        {
            FatalIOErrorInFunction(properties)
                << "Invalid fastSpectral angular/radial resolution, "
                << "cutoffRadius, or KnPrime." << exit(FatalIOError);
        }

        const scalar dx = xi_[1].z() - xi_[0].z();
        const scalar gridScale = max(mag(dx), scalar(1));
        const vector spacing
        (
            xi_[nXiPerDim_*nXiPerDim_].x() - xi_[0].x(),
            xi_[nXiPerDim_].y() - xi_[0].y(),
            xi_[1].z() - xi_[0].z()
        );

        if
        (
            mag(spacing.x() - dx) > 1e-10*gridScale
         || mag(spacing.y() - dx) > 1e-10*gridScale
         || mag(spacing.z() - dx) > 1e-10*gridScale
        )
        {
            FatalIOErrorInFunction(properties)
                << "fastSpectral requires a uniform cubic velocity grid."
                << exit(FatalIOError);
        }

        const vector gridCentre =
            xi_[0] + 0.5*(nXiPerDim_ - 1)*spacing;

        if (mag(gridCentre) > 1e-10*gridScale*nXiPerDim_)
        {
            FatalIOErrorInFunction(properties)
                << "fastSpectral requires a velocity grid centered at zero."
                << exit(FatalIOError);
        }

        spectralPaddedN_ =
            fastSpectralZeroPadding_
          ? max(2*nXiPerDim_, fastSpectralPaddingFactor_*nXiPerDim_)
          : nXiPerDim_;

        if (fastSpectralZeroPadding_ && fastSpectralPaddingFactor_ < 2)
        {
            FatalIOErrorInFunction(properties)
                << "fastSpectral.paddingFactor must be >= 2 when "
                << "zeroPadding is enabled." << exit(FatalIOError);
        }

        velocityFft_.reset(nXiPerDim_);
        convolutionFft_.reset(spectralPaddedN_);
        const label M = fastSpectralAngularResolution_;
        const label nDirections = (M - 1)*M;
        spectralDirections_.setSize(nDirections);
        spectralDirectionWeights_.setSize(nDirections);
        spectralPhi_.setSize(nDirections);
        spectralPsi_.setSize(nDirections);
        spectralLoss_.setSize(xi_.size(), 0.0);

        const scalar halfWidth = 0.5*nXiPerDim_*dx;
        const scalar waveScale =
            constant::mathematical::pi/halfWidth;
        label directioni = 0;

        for (label p = 1; p < M; ++p)
        {
            const scalar theta =
                constant::mathematical::pi*p/M;
            const scalar sinTheta = Foam::sin(theta);

            for (label q = 1; q <= M; ++q)
            {
                const scalar phi =
                    constant::mathematical::pi*q/M;
                const vector direction
                (
                    sinTheta*Foam::cos(phi),
                    sinTheta*Foam::sin(phi),
                    Foam::cos(theta)
                );

                spectralDirections_[directioni] = direction;
                spectralDirectionWeights_[directioni] = sinTheta;
                spectralPhi_[directioni].setSize(xi_.size());
                spectralPsi_[directioni].setSize(xi_.size());

                forAll(xi_, modei)
                {
                    const label n = nXiPerDim_;
                    const label i = modei/(n*n);
                    const label j = (modei/n)%n;
                    const label k = modei%n;
                    const vector wave
                    (
                        waveScale*(i - n/2),
                        waveScale*(j - n/2),
                        waveScale*(k - n/2)
                    );
                    const scalar parallel = wave & direction;
                    const scalar perpendicular =
                        Foam::sqrt
                        (
                            max(magSqr(wave) - sqr(parallel), 0.0)
                        );

                    spectralPhi_[directioni][modei] =
                        radialKernelPhi
                        (
                            fastSpectralAlpha_ + fastSpectralGamma_,
                            parallel
                        );
                    spectralPsi_[directioni][modei] =
                        radialKernelPsi(perpendicular);

                    spectralLoss_[modei] +=
                        sinTheta
                       *spectralPhi_[directioni][modei]
                       *spectralPsi_[directioni][modei];
                }

                ++directioni;
            }
        }
    }

    label flatVelocityIndex
    (
        const label i,
        const label j,
        const label k,
        const label n
    ) const
    {
        return (i*n + j)*n + k;
    }

    complexField paddedTransform(const complexField& spectrum) const
    {
        const label n = nXiPerDim_, paddedN = spectralPaddedN_;
        complexField padded(paddedN*paddedN*paddedN, complex(0, 0));
        for (label i=0; i<n; ++i)
            for (label j=0; j<n; ++j)
                for (label k=0; k<n; ++k)
                    padded[flatVelocityIndex(i,j,k,paddedN)] =
                        spectrum[flatVelocityIndex(i,j,k,n)];
        convolutionFft_.transform(padded);
        return padded;
    }

    void finishConvolution
    (
        complexField& transformed, const complexField& other,
        complexField& result
    ) const
    {
        forAll(transformed, i) transformed[i] *= other[i];
        convolutionFft_.transform(transformed, true);
        const label n = nXiPerDim_, paddedN = spectralPaddedN_;
        const scalar inverseSize = 1.0/transformed.size();
        for (label i=0; i<n; ++i)
            for (label j=0; j<n; ++j)
                for (label k=0; k<n; ++k)
                {
                    label a=i+n/2, b=j+n/2, c=k+n/2;
                    if (!fastSpectralZeroPadding_)
                    {
                        a %= paddedN; b %= paddedN; c %= paddedN;
                    }
                    result[flatVelocityIndex(i,j,k,n)] =
                        inverseSize*transformed[flatVelocityIndex(a,b,c,paddedN)];
                }
    }

    void spectralConvolution
    (
        const complexField& lhs, const complexField& rhs,
        complexField& result
    ) const
    {
        complexField left(paddedTransform(lhs));
        const complexField right(paddedTransform(rhs));
        finishConvolution(left, right, result);
    }

    void cachedConvolution
    (
        const complexField& varying, const label cacheIndex,
        complexField& result
    ) const
    {
        complexField transformed(paddedTransform(varying));
        finishConvolution(transformed, referenceConvolution_[cacheIndex], result);
    }

    complexField velocitySpectrum
    (
        const scalarList& distribution
    ) const
    {
        const label n = nXiPerDim_;
        const label nDV = xi_.size();
        complexField unshifted(nDV, complex(0.0, 0.0));

        forAll(unshifted, i)
        {
            unshifted[i] = complex(distribution[i], 0.0);
        }

        velocityFft_.transform(unshifted);

        complexField fHat(nDV, complex(0.0, 0.0));
        forAll(fHat, i)
        {
            const label a = (i/(n*n) + n - n/2)%n;
            const label b = ((i/n)%n + n - n/2)%n;
            const label c = (i%n + n - n/2)%n;
            fHat[i] = unshifted[flatVelocityIndex(a, b, c, n)]/scalar(nDV);
        }

        return fHat;
    }

    // Direction-separated gain/loss convolutions. Supplying a reference adds
    // both bilinear cross terms required by the LBE linearization.
    // FFT ordering and normalization must agree with velocitySpectrum().
    scalarField fastSpectralCollision
    (
        const scalarList& distribution,
        const complexField* reference = nullptr
    ) const
    {
        const label n = nXiPerDim_;
        const label nDV = xi_.size();
        const complexField fHat(velocitySpectrum(distribution));
        const complexField& other = reference ? *reference : fHat;
        const bool cached = reference && referenceConvolution_.size();
        complexField unshifted(nDV, complex(0.0, 0.0));

        complexField gain(nDV, complex(0.0, 0.0));
        complexField t1(nDV, complex(0.0, 0.0));
        complexField t2(nDV, complex(0.0, 0.0));
        complexField convolution(nDV, complex(0.0, 0.0));

        forAll(spectralDirections_, directioni)
        {
            forAll(fHat, modei)
            {
                t1[modei] =
                    fHat[modei]*spectralPhi_[directioni][modei];
                t2[modei] =
                    other[modei]*spectralPsi_[directioni][modei];
            }

            if (cached) cachedConvolution(t1, 2*directioni+1, convolution);
            else spectralConvolution(t1, t2, convolution);

            forAll(gain, modei)
            {
                gain[modei] +=
                    spectralDirectionWeights_[directioni]
                   *convolution[modei];
            }

            if (reference)
            {
                forAll(fHat, modei)
                {
                    t1[modei] = other[modei]*spectralPhi_[directioni][modei];
                    t2[modei] = fHat[modei]*spectralPsi_[directioni][modei];
                }
                if (cached) cachedConvolution(t2, 2*directioni, convolution);
                else spectralConvolution(t1, t2, convolution);
                forAll(gain, modei)
                {
                    gain[modei] +=
                        spectralDirectionWeights_[directioni]*convolution[modei];
                }
            }
        }

        forAll(t2, modei)
        {
            t2[modei] = other[modei]*spectralLoss_[modei];
        }

        if (cached) cachedConvolution(fHat, 2*spectralDirections_.size(), convolution);
        else spectralConvolution(fHat, t2, convolution);

        forAll(gain, modei) gain[modei] -= convolution[modei];
        if (reference)
        {
            forAll(t2, modei) t2[modei] = fHat[modei]*spectralLoss_[modei];
            if (cached) cachedConvolution(t2, 2*spectralDirections_.size()+1, convolution);
            else spectralConvolution(other, t2, convolution);
            forAll(gain, modei) gain[modei] -= convolution[modei];
        }

        const scalar prefactor =
            collisionScale_
           *4.0*sqr(constant::mathematical::pi)
           /(
                fastSpectralKnPrime_
               *sqr(scalar(fastSpectralAngularResolution_))
            );
        complexField qHat(nDV, complex(0.0, 0.0));

        forAll(qHat, modei)
        {
            qHat[modei] =
                prefactor*gain[modei];
        }

        forAll(qHat, i)
        {
            const label a = (i/(n*n) + n - n/2)%n;
            const label b = ((i/n)%n + n - n/2)%n;
            const label c = (i%n + n - n/2)%n;
            unshifted[flatVelocityIndex(a, b, c, n)] = qHat[i];
        }
        velocityFft_.transform(unshifted, true);

        scalarField source(nDV, 0.0);

        forAll(source, dv)
        {
            source[dv] = unshifted[dv].real();
        }

        return source;
    }

    // Cache reference-only Fourier products or the direct sparse Jacobian.
    // This cache is valid only for the current grid, kernel parameters and M0.
    void prepareLinearization(const scalarList& reference)
    {
        if (collisionOperator_ == "fastSpectral")
        {
            referenceSpectrum_ = velocitySpectrum(reference);
            if (cacheLinearizedCollision_)
            {
                const label count = spectralDirections_.size();
                referenceConvolution_.setSize(2*count+2);
                complexField product(referenceSpectrum_.size());
                for (label directioni=0; directioni<count; ++directioni)
                {
                    forAll(product, i)
                        product[i] = referenceSpectrum_[i]*spectralPhi_[directioni][i];
                    referenceConvolution_[2*directioni] = paddedTransform(product);
                    forAll(product, i)
                        product[i] = referenceSpectrum_[i]*spectralPsi_[directioni][i];
                    referenceConvolution_[2*directioni+1] = paddedTransform(product);
                }
                forAll(product, i) product[i] = referenceSpectrum_[i]*spectralLoss_[i];
                referenceConvolution_[2*count] = paddedTransform(product);
                referenceConvolution_[2*count+1] = paddedTransform(referenceSpectrum_);
            }
        }
        else if (collisionOperator_ == "tcheremissine" && cacheLinearizedCollision_)
        {
            List<Map<scalar>> rows(xi_.size());
            tcheremissineCollision(reference, nullptr, &rows);
            linearRowOffsets_.setSize(xi_.size()+1, 0);
            forAll(rows, i) linearRowOffsets_[i+1] = linearRowOffsets_[i]+rows[i].size();
            linearColumns_.setSize(linearRowOffsets_.last());
            linearValues_.setSize(linearColumns_.size());
            forAll(rows, i)
            {
                const labelList columns(rows[i].sortedToc());
                forAll(columns, j)
                {
                    const label entry = linearRowOffsets_[i]+j;
                    linearColumns_[entry] = columns[j];
                    linearValues_[entry] = rows[i][columns[j]];
                }
            }
            Info<< "LBE cached direct collision: " << linearValues_.size()
                << " matrix entries" << nl;
        }
    }

    // The discrete derivative is applied to signed g, with zero source at g=0.
    scalarField linearizedCollision
    (
        const scalarList& reference,
        const scalarList& perturbation
    ) const
    {
        if (linearRowOffsets_.size())
        {
            scalarField source(xi_.size(), 0);
            forAll(source, row)
                for (label i=linearRowOffsets_[row]; i<linearRowOffsets_[row+1]; ++i)
                    source[row] += linearValues_[i]*perturbation[linearColumns_[i]];
            return source;
        }
        scalarField source = collisionOperator_ == "tcheremissine"
          ? tcheremissineCollision(reference, &perturbation)
          : fastSpectralCollision(perturbation, &referenceSpectrum_);
        if (collisionOperator_ == "fastSpectral"
            && fastSpectralConservationCorrection_)
            correctCollisionMoments(source);
        return source;
    }

    // Subtract the invariant-basis component so all five weighted source
    // moments vanish. Scaling the basis improves the 5x5 system conditioning.
    // This correction alone is not a positivity constraint.
    void correctCollisionMoments(scalarField& source) const
    {
        const scalar velocityScale =
            max(maxDiscreteVelocityMagnitude(), scalar(1));
        scalar A[5][5];
        scalar b[5];
        scalar lambda[5] = {0.0, 0.0, 0.0, 0.0, 0.0};

        for (label i = 0; i < 5; ++i)
        {
            b[i] = 0.0;

            for (label j = 0; j < 5; ++j)
            {
                A[i][j] = 0.0;
            }
        }

        forAll(xi_, dv)
        {
            const scalar scaledEnergy =
                magSqr(xi_[dv])/sqr(velocityScale);
            const scalar basis[5] =
            {
                1.0,
                xi_[dv].x()/velocityScale,
                xi_[dv].y()/velocityScale,
                xi_[dv].z()/velocityScale,
                scaledEnergy
            };
            const scalar weight = weights_[dv].value();

            for (label i = 0; i < 5; ++i)
            {
                b[i] += weight*basis[i]*source[dv];

                for (label j = 0; j < 5; ++j)
                {
                    A[i][j] += weight*basis[i]*basis[j];
                }
            }
        }

        if (!solveMomentSystem5(A, b, lambda))
        {
            FatalErrorInFunction
                << "Fast spectral five-moment correction matrix is singular."
                << exit(FatalError);
        }

        forAll(xi_, dv)
        {
            const scalar scaledEnergy =
                magSqr(xi_[dv])/sqr(velocityScale);
            source[dv] -=
                lambda[0]
              + lambda[1]*xi_[dv].x()/velocityScale
              + lambda[2]*xi_[dv].y()/velocityScale
              + lambda[3]*xi_[dv].z()/velocityScale
                + lambda[4]*scaledEnergy;
        }
    }

    void initialiseCollision(const dictionary& properties)
    {
        cacheLinearizedCollision_ =
            properties.lookupOrDefault<Switch>("cacheLinearizedCollision", true);
        collisionOperator_ =
            properties.lookupOrDefault<word>("collisionOperator", "fastSpectral");
        collisionScale_ =
            properties.lookupOrDefault<scalar>("collisionScale", 1);
        collisionExponent_ =
            properties.lookupOrDefault<scalar>("collisionExponent", 0);
        const dictionary& tcheremissineDict =
            properties.optionalSubDict("tcheremissine");
        tcheremissineAngularSamples_ =
            tcheremissineDict.lookupOrDefault<label>
            (
                "angularSamples",
                tcheremissineAngularSamples_
            );
        tcheremissinePairStride_ =
            tcheremissineDict.lookupOrDefault<label>
            (
                "pairStride",
                tcheremissinePairStride_
            );
        minimumCollisionProduct_ =
            tcheremissineDict.lookupOrDefault<scalar>
            (
                "minimumProduct",
                minimumCollisionProduct_
            );

        const dictionary& fastSpectralDict =
            properties.optionalSubDict("fastSpectral");
        fastSpectralAngularResolution_ =
            fastSpectralDict.lookupOrDefault<label>
            (
                "angularResolution",
                fastSpectralAngularResolution_
            );
        fastSpectralRadialResolution_ =
            fastSpectralDict.lookupOrDefault<label>
            (
                "radialResolution",
                fastSpectralRadialResolution_
            );
        fastSpectralPaddingFactor_ =
            fastSpectralDict.lookupOrDefault<label>
            (
                "paddingFactor",
                fastSpectralPaddingFactor_
            );
        fastSpectralCutoffRadius_ =
            fastSpectralDict.lookupOrDefault<scalar>
            (
                "cutoffRadius",
                fastSpectralCutoffRadius_
            );
        fastSpectralKnPrime_ =
            fastSpectralDict.lookupOrDefault<scalar>
            (
                "KnPrime",
                fastSpectralKnPrime_
            );
        fastSpectralAlpha_ =
            fastSpectralDict.lookupOrDefault<scalar>
            (
                "alpha",
                fastSpectralAlpha_
            );
        fastSpectralGamma_ =
            fastSpectralDict.lookupOrDefault<scalar>
            (
                "gamma",
                fastSpectralGamma_
            );
        fastSpectralZeroPadding_ =
            fastSpectralDict.lookupOrDefault<Switch>
            (
                "zeroPadding",
                true
            );
        fastSpectralConservationCorrection_ =
            fastSpectralDict.lookupOrDefault<Switch>
            (
                "conservationCorrection",
                true
            );

        if
        (
            collisionOperator_ != "relaxation"
         && collisionOperator_ != "tcheremissine"
         && collisionOperator_ != "fastSpectral"
        )
        {
            FatalIOErrorInFunction(properties)
                << "collisionOperator must be relaxation, tcheremissine or "
                << "fastSpectral; found " << collisionOperator_
                << exit(FatalIOError);
        }

        if (collisionOperator_ == "relaxation")
        {
            return;
        }

        if (collisionScale_ < 0)
        {
            FatalIOErrorInFunction(properties)
                << "collisionScale must be nonnegative." << exit(FatalIOError);
        }

        if (tcheremissineAngularSamples_ < 1)
        {
            FatalIOErrorInFunction(properties)
                << "tcheremissine.angularSamples must be >= 1."
                << exit(FatalIOError);
        }

        if (tcheremissinePairStride_ < 1 || minimumCollisionProduct_ <= 0)
        {
            FatalIOErrorInFunction(properties)
                << "tcheremissine requires pairStride >= 1 and minimumProduct > 0."
                << exit(FatalIOError);
        }

        if (collisionOperator_ == "tcheremissine")
        {
            const scalar pairCount = 0.5*xi_.size()*(scalar(xi_.size())+1);
            const label maxPairCount =
                tcheremissineDict.lookupOrDefault<label>("maxPairCount", 2000000);
            if (pairCount > maxPairCount)
            {
                FatalIOErrorInFunction(properties)
                    << "Direct pair quadrature needs " << pairCount
                    << " stored pairs, exceeding tcheremissine.maxPairCount="
                    << maxPairCount << ". Use fastSpectral for large grids."
                    << exit(FatalIOError);
            }
            buildCollisionPairGroups();
        }
        else if (collisionOperator_ == "fastSpectral")
        {
            buildFastSpectralWeights(properties);
        }

    }

};
}
#endif
