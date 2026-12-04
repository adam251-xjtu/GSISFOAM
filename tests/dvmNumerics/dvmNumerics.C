#include "fvCFD.H"
#include "dvmKineticSolver.H"
#include "macro/implicitMacroCorrection.H"

namespace Foam
{

class dvmNumericsTest
{
    static void check(const bool condition, const char* message)
    {
        if (!condition)
        {
            FatalErrorInFunction << "FAIL: " << message << exit(FatalError);
        }
    }

    static void grid(dvmKineticSolver& s, const label n, const scalar L)
    {
        s.nXiPerDim_ = n;
        s.xi_.setSize(n*n*n);
        s.weights_.setSize(n*n*n);
        const scalar dx = 2*L/n;
        forAll(s.xi_, dv)
        {
            s.xi_[dv] = vector
            (
                -L + (dv/(n*n) + 0.5)*dx,
                -L + ((dv/n)%n + 0.5)*dx,
                -L + (dv%n + 0.5)*dx
            );
            s.weights_.set
            (
                dv, new dimensionedScalar
                (
                    "w", gsisDimensions::dimVelocityWeight, dx*dx*dx
                )
            );
        }
    }

    static scalar momentError(const dvmKineticSolver& s, const scalarField& q)
    {
        scalar moment[5] = {};
        scalar scale = 0;
        const scalar v = s.maxDiscreteVelocityMagnitude();
        forAll(q, i)
        {
            const vector c = s.xi_[i]/v;
            const scalar b[5] = {1, c.x(), c.y(), c.z(), magSqr(c)};
            const scalar w = s.weights_[i].value();
            scale += w*mag(q[i]);
            for (label a = 0; a < 5; ++a) moment[a] += w*b[a]*q[i];
        }
        scalar error = 0;
        for (label a = 0; a < 5; ++a) error = max(error, mag(moment[a]));
        return error/max(scale, scalar(1e-30));
    }

    static void convolution(dvmKineticSolver& s, const label n, const bool pad)
    {
        s.nXiPerDim_ = n;
        s.fastSpectralZeroPadding_ = pad;
        s.spectralPaddedN_ = pad ? 2*n : n;
        s.convolutionFft_.reset(s.spectralPaddedN_);
        complexField a(n*n*n), b(n*n*n), actual(n*n*n), reference
        (
            n*n*n, complex(0, 0)
        );
        forAll(a, i)
        {
            a[i] = complex(Foam::sin(0.3*i), Foam::cos(0.21*i));
            b[i] = complex(Foam::cos(0.13*i), Foam::sin(0.47*i));
        }
        s.spectralConvolution(a, b, actual);
        forAll(a, l)
        {
            forAll(b, m)
            {
                label x = l/(n*n) + m/(n*n) - n/2;
                label y = (l/n)%n + (m/n)%n - n/2;
                label z = l%n + m%n - n/2;
                if (pad && (x<0 || x>=n || y<0 || y>=n || z<0 || z>=n))
                    continue;
                x = (x+n)%n; y = (y+n)%n; z = (z+n)%n;
                reference[(x*n+y)*n+z] += a[l]*b[m];
            }
        }
        scalar error = 0, scale = 0;
        forAll(actual, i)
        {
            error = max(error, mag(actual[i]-reference[i]));
            scale = max(scale, mag(reference[i]));
        }
        Info<< "TEST convolution n=" << n << ", padding=" << pad
            << ", relative error=" << error/scale << nl;
        check(error/scale < 1e-12, "FFT convolution versus direct sum");
    }

    static scalar bkw(const vector& v, const scalar K)
    {
        const scalar v2 = magSqr(v);
        return Foam::exp(-v2/(2*K))
            /(2*Foam::pow(2*constant::mathematical::pi*K, 1.5))
            *((5*K-3)/K + (1-K)*v2/(K*K));
    }

    static void batchEquilibria(dvmKineticSolver& s)
    {
        const scalarField rho(s.rho_.primitiveField()), T(s.T_.primitiveField());
        const vectorField U(s.U_.primitiveField()), heat(s.relaxationHeatFlux_);
        const symmTensorField stress(s.relaxationStress_);
        const word model(s.collisionModel_);
        const Switch bound(s.boundCollisionEquilibrium_);
        const scalar floor = s.minDistribution_;
        forAll(s.rho_, celli)
        {
            s.rho_[celli] = 0.9+0.02*celli;
            s.U_[celli] = vector(0.12, -0.08, 0.04);
            s.T_[celli] = 0.8+0.03*celli;
            s.relaxationHeatFlux_[celli] = vector(0.4, -0.2, 0.1);
            s.relaxationStress_[celli] = symmTensor(0.1, 0.02, 0, -0.04, 0.01, -0.06);
        }
        // A non-positive ES covariance must take the same Maxwellian fallback.
        s.relaxationStress_[0] = symmTensor(8, 0, 0, -4, 0, -4);
        s.minDistribution_ = 1e-8;
        const wordList models({"BGK", "Shakhov", "ESBGK"});
        forAll(models, modeli)
        {
            s.collisionModel_ = models[modeli];
            for (label bounded = 0; bounded < 2; ++bounded)
            {
                s.boundCollisionEquilibrium_ = bool(bounded);
                const List<scalarField> batch(s.batchedCollisionEquilibria());
                scalar error = 0, scale = VSMALL;
                forAll(batch, dv)
                {
                    const volScalarField reference(s.collisionEquilibrium(dv));
                    error = max
                    (
                        error, max(mag(batch[dv]-reference.primitiveField()))
                    );
                    scale = max(scale, max(mag(reference.primitiveField())));
                }
                Info<< "TEST batched " << models[modeli] << ", bounded=" << bounded
                    << ", relative error=" << error/scale << nl;
                check(error/scale < 5e-14, "batched equilibrium matches reference");
            }
        }
        s.rho_.primitiveFieldRef() = rho;
        s.U_.primitiveFieldRef() = U;
        s.T_.primitiveFieldRef() = T;
        s.relaxationStress_ = stress;
        s.relaxationHeatFlux_ = heat;
        s.collisionModel_ = model;
        s.boundCollisionEquilibrium_ = bound;
        s.minDistribution_ = floor;
    }

    static void implicitCorrection(dvmKineticSolver& s)
    {
        volScalarField probe
        (
            IOobject
            (
                "implicitProbe", s.mesh_.time().timeName(), s.mesh_,
                IOobject::NO_READ, IOobject::NO_WRITE, false
            ),
            s.rhoE_
        );
        const wordList originalPatchTypes(probe.boundaryField().types());
        forAll(probe, celli) probe[celli] = 1+0.03*celli;
        const surfaceScalarField flux
        (
            "implicitProbeFlux",
            s.mesh_.Sf() & dimensionedVector("u", dimVelocity, vector(0.7, 0.3, 0))
        );
        const surfaceScalarField diffusivity
        (
            IOobject
            (
                "implicitProbeDiffusivity", s.mesh_.time().timeName(), s.mesh_,
                IOobject::NO_READ, IOobject::NO_WRITE, false
            ),
            s.mesh_, dimensionedScalar("diffusivity", dimArea/dimTime, 0.2)
        );
        for (label advection = 0; advection < 2; ++advection)
        {
            fvScalarMatrix equation
            (
                fvm::Sp(dimensionedScalar("inverseTime", dimless/dimTime, 3), probe)
            );
            const volScalarField original(equation & probe);
            addImplicitMacroCorrection
            (
                equation, probe, flux, diffusivity, bool(advection)
            );
            check
            (
                probe.boundaryField().types() == originalPatchTypes,
                "implicit correction preserves physical boundary types"
            );
            const volScalarField corrected(equation & probe);
            const scalar error = max
            (
                mag(corrected.primitiveField()-original.primitiveField())
            )/max(max(mag(original.primitiveField())), scalar(1));
            Info<< "TEST implicit defect cancellation, advection=" << advection
                << ", relative error=" << error << nl;
            check(error < 1e-12, "implicit correction preserves nonlinear residual");
            check
            (
                sum(mag(equation.upper())) > 0,
                "implicit correction couples neighboring cells"
            );
        }
    }

public:
    static void runMoments(dvmKineticSolver& s)
    {
        // Compare all hydrodynamic and central moments on a non-equilibrium
        // distribution, including kinetic wall/cyclic patch values.
        List<scalarField> saved(s.f_.size());
        forAll(s.f_, dv)
        {
            saved[dv] = s.f_[dv].primitiveField();
            forAll(s.f_[dv], celli)
                s.f_[dv][celli] *= 1+0.05*Foam::sin(0.31*dv+0.27*celli);
        }
        s.correctDistributionBoundaryConditions();
        s.extractMomentsFields();
        const volScalarField density(s.rhoMoment_), temperature(s.TMoment_), energy(s.rhoE_);
        const volVectorField velocity(s.UMoment_), heat(s.qKinetic_);
        const volSymmTensorField stress(s.sigmaKinetic_);
        s.extractMomentsFused();
        scalar error = 0;
        const auto compare = [&](const auto& actual, const auto& reference)
        {
            scalar delta = max(mag(actual.primitiveField()-reference.primitiveField()));
            scalar scale = max(mag(reference.primitiveField()));
            Info<< "  " << actual.name() << ": internal " << delta << nl;
            forAll(actual.boundaryField(), p)
            {
                if (!actual.boundaryField()[p].size()) continue;
                delta = max(delta, max(mag(actual.boundaryField()[p]-reference.boundaryField()[p])));
                scale = max(scale, max(mag(reference.boundaryField()[p])));
                Info<< "    patch " << p << " delta="
                    << max(mag(actual.boundaryField()[p]-reference.boundaryField()[p])) << nl;
            }
            error = max(error, delta/max(scale, scalar(1e-20)));
        };
        compare(s.rhoMoment_, density); compare(s.TMoment_, temperature);
        compare(s.rhoE_, energy); compare(s.UMoment_, velocity);
        compare(s.qKinetic_, heat); compare(s.sigmaKinetic_, stress);
        Info<< "TEST fused moments including patches, relative error=" << error << nl;
        check(error < 5e-12, "fused extraction matches field arithmetic");
        scalarList reference, accelerated;
        s.fillCellMaxwellian(1.1, vector(0.03,-0.02,0.01), 1.05, reference);
        forAll(reference, dv) reference[dv] *= 1+0.02*Foam::sin(0.7*dv);
        accelerated = reference;
        const Switch fused(s.fusedMoments_);
        label activations = 0;
        scalar projectionError = GREAT;
        s.fusedMoments_ = false;
        check(s.projectCellMoments(reference,1.1,vector(0.03,-0.02,0.01),1.05,
            activations,projectionError), "reference five-moment projection");
        s.fusedMoments_ = true;
        check(s.projectCellMoments(accelerated,1.1,vector(0.03,-0.02,0.01),1.05,
            activations,projectionError), "accelerated five-moment projection");
        const scalar projectionDifference = max(mag(accelerated-reference))/max(mag(reference));
        Info<< "TEST accelerated projection relative error=" << projectionDifference << nl;
        check(projectionDifference < 5e-12, "accelerated projection matches reference");
        check(s.projectCellMoments(accelerated,1.1,vector(0.03,-0.02,0.01),1.05,
            activations,projectionError), "already conservative projection fast return");
        s.fusedMoments_ = fused;
        forAll(s.f_, dv) s.f_[dv].primitiveFieldRef() = saved[dv];
        s.correctDistributionBoundaryConditions();
        s.extractMoments();
    }

    static void runBoundary(dvmKineticSolver& s)
    {
        s.beginMacroBoundaryUpdate();
        List<List<dvmBoundaryFlux>> baseline(s.mesh_.boundary().size());
        forAll(s.macroBoundaryFaces_, patchi)
        {
            baseline[patchi].setSize(s.macroBoundaryFaces_[patchi].size());
            forAll(baseline[patchi], facei)
            {
                const auto& face = s.macroBoundaryFaces_[patchi][facei];
                check
                (
                    s.macroBoundaryFlux(patchi, facei, baseline[patchi][facei]),
                    "macro boundary flux available"
                );
                const dvmBoundaryFlux exact = (face.outgoing+face.incoming)*face.area;
                const dvmBoundaryFlux delta = baseline[patchi][facei]-exact;
                check
                (
                    mag(delta.mass)+mag(delta.momentum)+mag(delta.energy) < 1e-12,
                    "zero macro increment recovers exact kinetic boundary flux"
                );
            }
        }
        s.rho_.primitiveFieldRef() *= 1.05;
        s.U_.primitiveFieldRef() += vector(0.02, 0.01, 0);
        s.T_.primitiveFieldRef() *= 1.1;
        scalar maxChange = 0, maxMass = 0, maxHeatError = 0;
        forAll(baseline, patchi)
        {
            forAll(baseline[patchi], facei)
            {
                const auto& face = s.macroBoundaryFaces_[patchi][facei];
                dvmBoundaryFlux flux;
                s.macroBoundaryFlux(patchi, facei, flux);
                maxChange = max
                (
                    maxChange, mag(flux.momentum-baseline[patchi][facei].momentum)
                    +mag(flux.energy-baseline[patchi][facei].energy)
                );
                if (face.wall)
                {
                    maxMass = max(maxMass, mag(flux.mass));
                    check(mag(flux.mass) < 1e-12, "incremental wall impermeability");
                    if (face.thermalType != "isothermal")
                    {
                        const scalar heatError =
                            mag(flux.energy+face.area*face.heatIntoGas);
                        maxHeatError = max(maxHeatError, heatError);
                        check(heatError < 1e-12, "incremental wall energy constraint");
                    }
                }
                else
                {
                    const dvmBoundaryFlux expected =
                        (face.outgoing+face.incoming
                         +dvmOutgoingMaxwellianFlux
                          (
                              s.rho_[face.cell], s.U_[face.cell], s.T_[face.cell],
                              s.transport_.R().value(), face.normal
                          )-face.equilibrium)*face.area;
                    check
                    (
                        mag(flux.mass-expected.mass)
                        +mag(flux.momentum-expected.momentum)
                        +mag(flux.energy-expected.energy) < 1e-12,
                        "far-field increment leaves incoming flux fixed"
                    );
                }
            }
        }
        check(maxChange > 1e-6, "boundary flux evolves inside macro iteration");
        s.extractMoments();
        s.updateKineticBoundaryFields();
        Info<< "TEST macro boundary increment=" << maxChange
            << ", wall mass error=" << maxMass
            << ", specified heat-flux error=" << maxHeatError << nl;
        Info<< "ALL DVM BOUNDARY UPDATE TESTS PASSED" << nl;
    }

    static void runFarField(dvmKineticSolver& s)
    {
        const label patchi = s.mesh_.boundaryMesh().findPatchID("movingWall");
        check(patchi >= 0, "far-field test patch exists");
        const dictionary& state = s.dvmProperties_.subDict("boundaries")
            .subDict("farFieldStates").subDict("movingWall");
        scalarList reference;
        s.fillCellMaxwellian
        (
            state.get<scalar>("rho"), state.get<vector>("U"),
            state.get<scalar>("T"), reference
        );
        const vectorField n(s.mesh_.boundary()[patchi].nf());

        // Perturb the gas-side state without changing the reservoir.
        s.rho_.boundaryFieldRef()[patchi] == scalar(9);
        s.U_.boundaryFieldRef()[patchi] == vector(-7, -6, 2);
        s.T_.boundaryFieldRef()[patchi] == scalar(5);
        forAll(s.f_, dv) s.f_[dv].primitiveFieldRef() *= 1.7;
        s.correctDistributionBoundaryConditions();
        forAll(s.f_, dv)
        {
            const scalarField internal
            (
                s.f_[dv].boundaryField()[patchi].patchInternalField()
            );
            forAll(n, facei)
            {
                const scalar expected = (s.xi_[dv] & n[facei]) < 0
                    ? reference[dv] : internal[facei];
                check
                (
                    mag(s.f_[dv].boundaryField()[patchi][facei]-expected)
                    < 1e-12,
                    "independent far-field incoming and outgoing states"
                );
            }
        }
        s.extractMoments();
        s.updateKineticBoundaryFields();
        check
        (
            mag(s.kineticBoundaryRho_.boundaryField()[patchi][0]
                -state.get<scalar>("rho")) > 1e-3,
            "gas-side mixed moment differs from reservoir density"
        );
        runBoundary(s);
        Info<< "ALL DVM FAR-FIELD TESTS PASSED" << nl;
    }

    static void run(dvmKineticSolver& s)
    {
        batchEquilibria(s);
        implicitCorrection(s);
        convolution(s, 5, true);
        convolution(s, 6, true);
        convolution(s, 5, false);
        convolution(s, 6, false);

        grid(s, 5, 4);
        s.buildCollisionPairGroups();
        s.tcheremissineAngularSamples_ = 2;
        scalarList equilibrium(s.xi_.size()), nonEquilibrium(s.xi_.size());
        forAll(equilibrium, i)
        {
            const vector v = s.xi_[i] - vector(0.1, -0.2, 0.05);
            equilibrium[i] = Foam::exp(-magSqr(v)/2)
                /Foam::pow(2*constant::mathematical::pi, 1.5);
            nonEquilibrium[i] = equilibrium[i]*(1 + 0.15*sqr(v.x()*v.y()));
        }
        scalarField qEq(s.tcheremissineCollision(equilibrium));
        scalarField qNeq(s.tcheremissineCollision(nonEquilibrium));
        Info<< "TEST Tcheremissine max equilibrium source=" << max(mag(qEq))
            << ", nonequilibrium source=" << max(mag(qNeq))
            << ", moment error=" << momentError(s, qNeq) << nl;
        check(max(mag(qEq)) < 1e-12, "Tcheremissine Maxwellian stationarity");
        check(max(mag(qNeq)) > 1e-6, "nonzero nonequilibrium collision");
        check(momentError(s, qNeq) < 1e-12, "Tcheremissine five invariants");

        scalarList projected(nonEquilibrium);
        label activations = 0;
        scalar error = GREAT;
        check
        (
            s.projectCellMoments
            (
                projected, 1.1, vector(0.1, 0.2, -0.1), 1.05,
                activations, error
            ),
            "positive conservative macro projection"
        );
        check(min(projected) >= 0, "projection positivity");
        Info<< "TEST projection normalized moment error=" << error << nl;
        check
        (
            !s.projectCellMoments
            (
                projected, 1, vector(100, 0, 0), 1, activations, error
            ),
            "infeasible projection rejection"
        );

        grid(s, 24, 8);
        s.fastSpectralZeroPadding_ = true;
        s.fastSpectralAlpha_ = 0;
        s.fastSpectralGamma_ = 0;
        s.fastSpectralAngularResolution_ = 8;
        s.fastSpectralRadialResolution_ = 256;
        s.fastSpectralKnPrime_ = 32*constant::mathematical::pi/5;
        s.buildFastSpectralWeights(s.dvmProperties_);
        equilibrium.setSize(s.xi_.size());
        nonEquilibrium.setSize(s.xi_.size());
        scalarField analytic(s.xi_.size());
        const scalar K = 0.7;
        forAll(equilibrium, i)
        {
            equilibrium[i] = Foam::exp(-magSqr(s.xi_[i])/2)
                /Foam::pow(2*constant::mathematical::pi, 1.5);
            nonEquilibrium[i] = bkw(s.xi_[i], K);
            analytic[i] = (bkw(s.xi_[i], K+1e-6)-bkw(s.xi_[i], K-1e-6))
                /2e-6*(1-K)/6;
        }
        qEq = s.fastSpectralCollision(equilibrium);
        qNeq = s.fastSpectralCollision(nonEquilibrium);
        const scalar bkwError = sum(mag(qNeq-analytic))/sum(mag(analytic));
        Info<< "TEST FSM Maxwellian max source=" << max(mag(qEq))
            << ", BKW relative L1 error=" << bkwError << nl;
        check(max(mag(qEq)) < 1e-4, "spectral Maxwellian truncation error");
        check(bkwError < 0.10, "spectral BKW source normalization and shape");
        s.correctCollisionMoments(qNeq);
        Info<< "TEST FSM corrected moment error=" << momentError(s, qNeq) << nl;
        check(momentError(s, qNeq) < 1e-12, "spectral five-invariant correction");

        s.readVelocitySpace();
        s.extractMoments();
        s.updateKineticBoundaryFields();
        forAll(s.mesh_.boundary(), patchi)
        {
            if (s.mesh_.boundary()[patchi].type() != "wall") continue;
            const vectorField n(s.mesh_.boundary()[patchi].nf());
            check
            (
                max(mag(s.kineticBoundaryU_.boundaryField()[patchi] & n))
                < 1e-12,
                "diffuse wall zero normal mass flux"
            );
            forAll(n, facei)
            {
                scalar massFlux = 0, energyFlux = 0;
                vector momentumFlux(vector::zero);
                forAll(s.xi_, dv)
                {
                    const scalar flux = s.weights_[dv].value()
                        *s.f_[dv].boundaryField()[patchi][facei]
                        *(s.xi_[dv] & n[facei]);
                    massFlux += flux;
                    momentumFlux += flux*s.xi_[dv];
                    energyFlux += flux*0.5*magSqr(s.xi_[dv]);
                }
                const scalar rho = s.kineticBoundaryRho_.boundaryField()[patchi][facei];
                const vector u = s.kineticBoundaryU_.boundaryField()[patchi][facei];
                const scalar t = s.kineticBoundaryT_.boundaryField()[patchi][facei];
                const scalar p = rho*s.transport_.R().value()*t;
                const scalar e = rho*(s.transport_.Cv().value()*t+0.5*magSqr(u));
                const symmTensor stress = s.sigmaKinetic_.boundaryField()[patchi][facei];
                const vector heat = s.qKinetic_.boundaryField()[patchi][facei];
                check(mag(massFlux-rho*(u & n[facei])) < 1e-12, "wall mass flux");
                check
                (
                    mag(momentumFlux-rho*(u & n[facei])*u-p*n[facei]
                        -(stress & n[facei])) < 1e-12,
                    "wall momentum flux decomposition"
                );
                check
                (
                    mag(energyFlux-(e+p)*(u & n[facei])
                        -(((stress & u)+heat) & n[facei])) < 1e-12,
                    "wall energy flux decomposition"
                );
            }
        }
        const label lid = s.mesh_.boundaryMesh().findPatchID("movingWall");
        check
        (
            mag(s.kineticBoundaryU_.boundaryField()[lid][0].x() - 0.2) > 1e-3,
            "wall gas slip distinct from solid wall speed"
        );
        check
        (
            mag(s.kineticBoundaryT_.boundaryField()[lid][0] - 1.1) > 1e-3,
            "gas temperature jump distinct from solid wall temperature"
        );
        Info<< "TEST kinetic wall U=" << s.kineticBoundaryU_.boundaryField()[lid][0]
            << ", T=" << s.kineticBoundaryT_.boundaryField()[lid][0] << nl;

        runBoundary(s);
        check(min(s.beta_.primitiveField()) > 0.99, "near-equilibrium beta");
        const scalar w = s.weights_[0].value();
        forAll(s.f_, dv)
        {
            s.f_[dv].primitiveFieldRef() =
                (dv == 0 || dv == s.f_.size()-1) ? 0.5/w : 0.0;
        }
        s.extractMoments();
        check(min(s.EcNSF_.primitiveField()) > 1, "strong nonequilibrium EcNSF");
        check(max(s.beta_.primitiveField()) == 0, "high breakdown beta cutoff");
        check(!s.wantsMacroFeedback(), "all-beta-zero bypasses synthetic solve");
        List<scalarField> before(s.f_.size());
        forAll(before, dv) before[dv] = s.f_[dv].primitiveField();
        s.rho_.primitiveFieldRef() = 1.2;
        s.U_.primitiveFieldRef() = vector(0.2, 0.1, 0);
        s.T_.primitiveFieldRef() = 1.1;
        s.projectFromMacro(s.rho_, s.U_, s.T_, 1);
        forAll(before, dv)
        {
            check
            (
                max(mag(before[dv]-s.f_[dv].primitiveField())) < 1e-14,
                "beta zero leaves kinetic state unchanged"
            );
        }
        Info<< "TEST nonequilibrium EcNSF=" << s.EcNSF_[0]
            << ", beta=" << s.beta_[0] << nl;
        Info<< "ALL DVM NUMERICAL TESTS PASSED" << nl;
    }
};

}

int main(int argc, char *argv[])
{
    Foam::argList::addBoolOption("farFieldOnly", "Test independent reservoir data");
    Foam::argList::addBoolOption("boundaryOnly", "Test inner-iteration boundary fluxes");
    Foam::argList::addBoolOption("momentsOnly", "Compare fused and field moment extraction");
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createFields.H"
    Foam::dvmKineticSolver solver
    (
        mesh, rho, U, T, rhoE, gsisTransport, sigmaKinetic, qKinetic,
        kineticBoundaryRho, kineticBoundaryU, kineticBoundaryT, kineticBoundaryP,
        momentErrorRho, momentErrorMomentum, momentErrorEnergy
    );
    if (args.found("momentsOnly"))
    {
        Foam::dvmNumericsTest::runMoments(solver);
    }
    else if (args.found("boundaryOnly"))
    {
        Foam::dvmNumericsTest::runBoundary(solver);
    }
    else if (args.found("farFieldOnly"))
    {
        Foam::dvmNumericsTest::runFarField(solver);
    }
    else
    {
        Foam::dvmNumericsTest::run(solver);
    }
    return 0;
}
