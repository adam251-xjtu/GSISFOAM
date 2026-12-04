#include "fvCFD.H"
#include "kineticSolverFactory.H"

using namespace Foam;

void check(bool success,const char* message)
{
    reduce(success,andOp<bool>());
    if (!success) FatalErrorInFunction << message << exit(FatalError);
}

int main(int argc,char** argv)
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createFields.H"
    const auto& kinetic=gsisProperties.subDict("kineticSolver");
    autoPtr<kineticSolverBase> solver=NewKineticSolver
    (
        kinetic,mesh,rho,U,T,rhoE,gsisTransport,sigmaKinetic,qKinetic,
        kineticBoundaryRho,kineticBoundaryU,kineticBoundaryT,kineticBoundaryP,
        momentErrorRho,momentErrorMomentum,momentErrorEnergy
    );
    const bool lbe=solver->type()=="LBE";
    const IOdictionary properties(IOobject(lbe ? "LBEProperties":"DVMProperties",
        runTime.constant(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE,false));
    const dictionary boundary=mergedBoundaryControls(mesh,properties.optionalSubDict("boundaries"));
    const bool frozen=boundary.get<word>("macroUpdate")=="frozen";
    solver->extractMoments(); solver->updateKineticBoundaryFields();
    solver->beginMacroBoundaryUpdate();
    const auto& temperature=mesh.lookupObject<surfaceScalarField>
        (lbe ? "lbeWallTemperature":"dvmWallTemperature");
    const auto& density=mesh.lookupObject<surfaceScalarField>
        (lbe ? "lbeWallDensity":"dvmWallDensity");
    List<scalarField> initialT(mesh.boundary().size()),initialR(initialT.size());
    forAll(initialT,p)
    {
        initialT[p]=temperature.boundaryField()[p];
        initialR[p]=density.boundaryField()[p];
    }
    List<List<dvmBoundaryFlux>> baseline(mesh.boundary().size());
    forAll(baseline,p)
    {
        if (mesh.boundary()[p].type()!="wall" && !kineticSymmetry(mesh.boundary()[p].type())) continue;
        baseline[p].setSize(mesh.boundary()[p].size());
        forAll(baseline[p],f)
            if (!solver->macroBoundaryFlux(p,f,baseline[p][f]))
                FatalErrorInFunction << "Missing wall flux" << exit(FatalError);
    }
    rho.primitiveFieldRef()*=1.0001;
    T.primitiveFieldRef()*=1.0002;
    U.primitiveFieldRef()+=vector(0.0001,0,0);
    scalar change=0,balance=0;
    forAll(baseline,p) forAll(baseline[p],f)
    {
        dvmBoundaryFlux flux;
        solver->macroBoundaryFlux(p,f,flux);
        const auto delta=flux-baseline[p][f];
        change=max(change,mag(delta.mass)+mag(delta.momentum)+mag(delta.energy));
        balance=max(balance,mag(flux.mass));
        if (kineticSymmetry(mesh.boundary()[p].type()))
        {
            const vector n=mesh.boundary()[p].nf()()[f];
            balance=max(balance,mag(flux.energy)+mag(flux.momentum-(flux.momentum & n)*n));
        }
    }
    reduce(change,maxOp<scalar>()); reduce(balance,maxOp<scalar>());
    check(frozen ? change<1e-14:change>1e-8,"Frozen/incremental flux contract");
    check(balance<1e-12,"Impermeable macro flux");
    solver->projectFromMacro(rho,U,T,0.5);
    List<scalarField> savedT(mesh.boundary().size()),savedR(savedT.size());
    scalar wallChange=0;
    forAll(savedT,p)
    {
        savedT[p]=temperature.boundaryField()[p];
        savedR[p]=density.boundaryField()[p];
        if (mesh.boundary()[p].type()=="wall")
            forAll(savedT[p],f)
                wallChange=max(wallChange,mag(savedT[p][f]-initialT[p][f])
                    +mag(savedR[p][f]-initialR[p][f]));
    }
    reduce(wallChange,maxOp<scalar>());
    check(frozen || wallChange>1e-10,"Eq. (39) must actually update the wall parameters");
    solver->updateKineticBoundaryFields();
    solver->updateKineticBoundaryFields();
    scalar drift=0;
    forAll(savedT,p) forAll(savedT[p],f)
        drift=max(drift,mag(savedT[p][f]-temperature.boundaryField()[p][f])
            +mag(savedR[p][f]-density.boundaryField()[p][f]));
    reduce(drift,maxOp<scalar>());
    check(drift<1e-14,"Boundary moment refresh must not overwrite Eq. (39)");
    solver->advance(); solver->extractMoments(); solver->updateKineticBoundaryFields();
    solver->beginMacroBoundaryUpdate();
    balance=0;
    forAll(baseline,p) forAll(baseline[p],f)
    {
        dvmBoundaryFlux flux;
        solver->macroBoundaryFlux(p,f,flux);
        balance=max(balance,mag(flux.mass));
    }
    reduce(balance,maxOp<scalar>());
    check(balance<1e-12,"Next kinetic step must restore discrete impermeability");
    Info<< "BOUNDARY LIFECYCLE PASS: " << solver->type()
        << " frozen=" << frozen << ", macro flux change=" << change
        << ", wall prediction change=" << wallChange
        << ", prediction overwrite=" << drift << ", kinetic mass error=" << balance << nl;
}
