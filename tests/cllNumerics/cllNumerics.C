#include "cllDiscreteOperator.H"

using namespace Foam;

void check(bool condition,const char* message)
{
    if (!condition) FatalErrorInFunction << message << exit(FatalError);
}

wallScatteringParameters parameters(scalar an,scalar st)
{
    dictionary d;
    d.add("reflection",word("CLL"));
    d.add("normalEnergyAccommodation",an);
    d.add("tangentialMomentumAccommodation",st);
    return wallScatteringParameters(d);
}

struct cllReferenceMoments
{
    vector velocity=Zero;
    scalar energy=0;
};

cllReferenceMoments cllAnalyticalBeamMoments
(
    const vector& incident,const vector& wallU,const vector& n,
    scalar theta,const wallScatteringParameters& model
)
{
    const vector c=incident-wallU;
    const scalar vn=c & n;
    const vector tangent=c-vn*n;
    const vector meanT=wallU+(1-model.sigmaT)*tangent;
    const scalar variance=model.alphaT()*theta;
    const auto normal=cllRiceMoments(vn,theta,model.alphaN);
    cllReferenceMoments result;
    result.velocity=meanT-normal.mean*n;
    result.energy=0.5*(normal.second+magSqr(meanT)+2*variance);
    return result;
}

int main()
{
    const vector n(0,0,1);
    const label nodes=9;
    const scalar dx=10.0/nodes;
    List<vector> xi(nodes*nodes*nodes);
    scalarList weights(xi.size(),dx*dx*dx),maxwell(xi.size()),dist(xi.size());
    forAll(xi,i)
    {
        xi[i]=vector(-5+(i/(nodes*nodes)+0.5)*dx,
            -5+((i/nodes)%nodes+0.5)*dx,-5+(i%nodes+0.5)*dx);
        maxwell[i]=std::exp(-0.5*magSqr(xi[i]));
        dist[i]=maxwell[i]*(1+0.05*sqr(xi[i].x())+0.08*xi[i].x());
    }
    dictionary controls;
    controls.add("balanceIterations",1000);
    for (const auto& model:List<wallScatteringParameters>
        {parameters(0,0),parameters(1,1),parameters(0.7,0.8),parameters(0,1),
         parameters(1,0),parameters(0.6,1.4)})
    {
        cllDiscreteOperator kernel(xi,weights,n,Zero,1,1,model,controls);
        const auto reflected=kernel.reflect(dist);
        const auto outgoing=velocityFlux(xi,weights,n,dist,true);
        const auto incoming=velocityFlux(xi,weights,n,reflected,false);
        check(mag(outgoing.mass+incoming.mass)<1e-12*outgoing.mass,"Discrete CLL impermeability");
        check(min(reflected)>=0,"Positive CLL reflection");
        const auto equilibrium=kernel.reflect(maxwell);
        scalar error=0,scale=0;
        forAll(xi,i) if ((xi[i] & n)<0)
        {
            error+=weights[i]*mag(equilibrium[i]-maxwell[i]);
            scale+=weights[i]*maxwell[i];
        }
        Info<< "CLL discrete an=" << model.alphaN << " sigmaT=" << model.sigmaT
            << " equilibrium L1 error=" << error/scale << nl;
        check(error/scale<1e-8,"Discrete CLL equilibrium preservation");
    }
    const auto model=parameters(0.4,0.6);
    const dvmBoundaryFlux out{2,vector(0.1,0.3,2.1),5};
    const scalar ne=2,heat=0.03;
    const scalar t=cllWallTemperature(cllThermalNumerator(out,ne,Zero,model),
        out.mass*(model.alphaN+model.alphaT()),heat,1,1e-12);
    const auto reflected=cllMacroIncoming(out,ne,vector(0.1,0.2,0),1,Zero,t,1,n,model);
    check(mag(out.mass+reflected.mass)<1e-14,"Macro CLL mass closure");
    check(mag(out.energy+reflected.energy+heat)<1e-13,"Macro CLL thermal closure");
    scalar previousError=GREAT;
    for (label count : {9,17})
    {
        const scalar spacing=8.0/(count-1);
        List<vector> velocities(count*count*count);
        scalarList quadrature(velocities.size()),beam(velocities.size(),0);
        label beamIndex=-1;
        forAll(velocities,i)
        {
            const label a=i/(count*count),b=(i/count)%count,c=i%count;
            velocities[i]=vector(-4+a*spacing,-4+b*spacing,-4+c*spacing);
            quadrature[i]=spacing*spacing*spacing
                *(a==0 || a==count-1 ? 0.5:1)
                *(b==0 || b==count-1 ? 0.5:1)
                *(c==0 || c==count-1 ? 0.5:1);
            if (mag(velocities[i]-vector(1,0,2))<1e-12) beamIndex=i;
        }
        check(beamIndex>=0,"Beam node");
        beam[beamIndex]=1/(2*quadrature[beamIndex]);
        dictionary limits;
        limits.add("maxKernelEntries",6000000);
        const auto scattering=parameters(0.7,0.8);
        cllDiscreteOperator op(velocities,quadrature,n,Zero,1,1,scattering,limits);
        const auto actual=velocityFlux(velocities,quadrature,n,op.reflect(beam),false);
        const auto exact=cllAnalyticalBeamMoments(vector(1,0,2),Zero,n,1,scattering);
        const scalar error=max(mag(actual.momentum+exact.velocity)/mag(exact.velocity),
            mag(actual.energy+exact.energy)/exact.energy);
        Info<< "CLL beam quadrature nodes=" << count << " relative moment error=" << error << nl;
        check(error<previousError,"CLL beam moments must improve under velocity refinement");
        previousError=error;
    }
    check(previousError<0.02,"Resolved CLL beam quadrature");
    Info<< "ALL CLL NUMERICAL TESTS PASSED" << nl;
}
