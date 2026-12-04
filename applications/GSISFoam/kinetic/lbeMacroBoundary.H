// Included in lbeKineticSolver's public section.
void updateKineticBoundaryFields() override
{
    if (!wallTemperature_)
    {
        wallTemperature_.reset(new surfaceScalarField
        (IOobject("lbeWallTemperature",mesh_.time().timeName(),mesh_,
                  IOobject::NO_READ,IOobject::AUTO_WRITE),mesh_,dimensionedScalar(dimTemperature,T0_)));
        wallDensity_.reset(new surfaceScalarField
        (IOobject("lbeWallDensity",mesh_.time().timeName(),mesh_,
                  IOobject::NO_READ,IOobject::AUTO_WRITE),mesh_,dimensionedScalar(dimDensity,rho0_)));
        correctPerturbationBoundaryConditions();
    }
    // Do not re-close the wall here: a pending Eq. (39) prediction must reach
    // the next transport solve. advance() re-enforces the kinetic constraints.
    kineticSolverBase::updateKineticBoundaryFields();
    scalar massError=0,heatError=0;
    forAll(mesh_.boundary(),p)
    {
        const auto& patch=mesh_.boundary()[p];
        if (patch.coupled() || patch.type()=="empty") continue;
        if (!listedPatch(patch.name(),wallPatchNames_) && !listedPatch(patch.name(),farFieldPatchNames_)
            && !kineticSymmetry(patch.type())) continue;
        forAll(patch,f)
        {
            scalar dr=0,energy=0;
            vector momentum=Zero,heat=Zero;
            symmTensor stress=Zero;
            forAll(xi_,dv)
            {
                const scalar wg=weights_[dv].value()*g_[dv].boundaryField()[p][f];
                const vector c=xi_[dv]-U0_;
                dr+=wg; momentum+=wg*c; energy+=wg*magSqr(c);
                stress+=wg*dev(symm(sqr(c)));
                heat+=0.5*wg*(magSqr(c)-5*theta0_)*c;
            }
            const scalar r=rho0_+dr;
            const scalar t=T0_+(energy-3*theta0_*dr)/(3*rho0_*transport_.R().value());
            kineticBoundaryRho_.boundaryFieldRef()[p][f]=r;
            kineticBoundaryU_.boundaryFieldRef()[p][f]=U0_+momentum/rho0_;
            kineticBoundaryT_.boundaryFieldRef()[p][f]=t;
            kineticBoundaryP_.boundaryFieldRef()[p][f]=r*transport_.R().value()*t;
            sigmaKinetic_.boundaryFieldRef()[p][f]=stress;
            qKinetic_.boundaryFieldRef()[p][f]=heat;
            if (listedPatch(patch.name(),wallPatchNames_))
            {
                const dictionary state=linearBoundaryState(p,true);
                const word type=state.lookupOrDefault<word>("thermalType","isothermal");
                scalar massFlux=0,energyFlux=0,scale=0;
                const vector n=patch.nf()()[f];
                forAll(xi_,dv)
                {
                    const scalar flux=weights_[dv].value()*(xi_[dv] & n)
                        *(M0_[dv]+g_[dv].boundaryField()[p][f]);
                    massFlux+=flux;
                    energyFlux+=0.5*flux*magSqr(xi_[dv]);
                    scale+=0.5*mag(flux)*magSqr(xi_[dv]);
                }
                massError=max(massError,mag(massFlux));
                if (type!="isothermal")
                {
                    const scalar Q=type=="heatFlux" ? state.get<scalar>("heatFlux") : 0;
                    heatError=max(heatError,mag(energyFlux+Q)/max(scale+mag(Q),VSMALL));
                }
            }
        }
    }
    rho_.correctBoundaryConditions(); U_.correctBoundaryConditions(); T_.correctBoundaryConditions();
    reduce(massError,maxOp<scalar>()); reduce(heatError,maxOp<scalar>());
    Info<< (wallPredictionPending_ ? "LBE predicted wall balance: max mass flux="
                                  : "LBE kinetic wall balance: max mass flux=") << massError
        << ", max relative thermal flux error=" << heatError << nl;
}

void beginMacroBoundaryUpdate() override
{
    macroBoundaryFaces_.setSize(mesh_.boundary().size());
    for (auto& faces : macroBoundaryFaces_) faces.clear();
    const auto& gsis=mesh_.lookupObject<IOdictionary>("GSISProperties").subDict("GSIS");
    if (!gsis.lookupOrDefault<Switch>("macroSolve",true)) return;
    forAll(mesh_.boundary(),p)
    {
        auto& faces=macroBoundaryFaces_[p]; faces.clear();
        const auto& patch=mesh_.boundary()[p];
        const bool specular=kineticSymmetry(patch.type());
        const bool wall=!specular && listedPatch(patch.name(),wallPatchNames_);
        if (patch.coupled() || patch.type()=="empty"
            || (!wall && !specular && !listedPatch(patch.name(),farFieldPatchNames_))) continue;
        if (!specular && (U_.boundaryField()[p].type()!="gsisKineticValue"
            || T_.boundaryField()[p].type()!="gsisKineticValue"
            || rho_.boundaryField()[p].type()!="gsisKineticValue"
            || mesh_.lookupObject<volScalarField>("p").boundaryField()[p].type()!="gsisKineticValue"))
            FatalErrorInFunction << "LBE incremental boundaries require gsisKineticValue for rho/U/T/p on "
                << patch.name() << exit(FatalError);
        const dictionary state=linearBoundaryState(p,wall);
        const vectorField normals(patch.nf());
        faces.setSize(patch.size());
        forAll(faces,f)
        {
            auto& face=faces[f]; face=linearBoundaryFace();
            face.cell=patch.faceCells()[f]; face.n=normals[f]; face.area=patch.magSf()[f]; face.wall=wall;
            face.specular=specular;
            if (wall)
            {
                face.scattering=wallScatteringParameters(state);
                face.specular=face.scattering.specular();
            }
            face.wallU=specular ? vector::zero:state.get<vector>("U");
            face.wallT=specular ? T0_:state.get<scalar>("T");
            face.type=state.lookupOrDefault<word>("thermalType","isothermal");
            face.heat=face.type=="heatFlux" ? state.get<scalar>("heatFlux") : 0;
            // The LBE moment definition integrates M0 analytically and g by
            // quadrature. Use the same split here to avoid a spurious reference
            // pressure jump on coarse velocity grids.
            face.outgoing=dvmOutgoingMaxwellianFlux(rho0_,U0_,T0_,transport_.R().value(),face.n);
            face.incoming=dvmOutgoingMaxwellianFlux(rho0_,U0_,T0_,transport_.R().value(),-face.n)*(-1);
            forAll(xi_,dv)
            {
                const scalar vn=xi_[dv] & face.n;
                const scalar w=weights_[dv].value()*vn*g_[dv].boundaryField()[p][f];
                auto& half=vn>0 ? face.outgoing : face.incoming;
                half.mass+=w; half.momentum+=w*xi_[dv]; half.energy+=0.5*w*magSqr(xi_[dv]);
            }
            face.equilibrium=linearizedOutgoingFlux(rho0_,U0_,T0_,transport_.R().value(),face.n,
                rho_[face.cell],U_[face.cell],T_[face.cell]);
            if (wall && !face.specular)
            {
                face.kineticState={wallDensity_().boundaryField()[p][f],wallTemperature_().boundaryField()[p][f]};
                if (!face.scattering.diffuse())
                {
                    face.initialRho=rho_[face.cell]; face.initialU=U_[face.cell]; face.initialT=T_[face.cell];
                    scalarList weights(xi_.size()),basis(xi_.size());
                    forAll(weights,i) weights[i]=weights_[i].value();
                    const auto& op=linearCll(face.n,face.scattering);
                    face.cllTemperature=velocityFlux(xi_,weights,face.n,op.temperatureResponse,false);
                    for (label k=0;k<5;++k)
                    {
                        vector u=U0_; if (k>=1 && k<=3) u[k-1]+=1;
                        forAll(basis,i) basis[i]=equilibriumValue
                            (i,rho0_+(k==0),u,T0_+(k==4));
                        face.cllOut[k]=velocityFlux(xi_,weights,face.n,basis,true);
                        face.cllIn[k]=velocityFlux(xi_,weights,face.n,op.reflect(basis),false);
                    }
                    face.initialPrediction=face.kineticState;
                    continue;
                }
                face.initialPrediction=linearDiffuseState(face.outgoing,rho0_,T0_,
                    transport_.R().value(),face.wallT,face.type,face.heat,face.wallU,face.n,U0_);
                face.reflected=linearDiffuseFlux(face.initialPrediction,rho0_,T0_,
                    transport_.R().value(),face.wallU,face.n,U0_);
            }
        }
    }
}

bool macroBoundaryFlux(label p, label f, dvmBoundaryFlux& result) const override
{
    if (p>=macroBoundaryFaces_.size() || macroBoundaryFaces_[p].empty()) return false;
    const auto& face=macroBoundaryFaces_[p][f];
    if (macroBoundaryUpdate_=="frozen")
    {
        result=(face.outgoing+face.incoming)*face.area;
        return true;
    }
    if (face.wall && !face.specular && !face.scattering.diffuse())
    {
        const vector du=U_[face.cell]-face.initialU;
        const scalar delta[5]={rho_[face.cell]-face.initialRho,du.x(),du.y(),du.z(),
            T_[face.cell]-face.initialT};
        dvmBoundaryFlux out,in;
        for (label k=0;k<5;++k)
        {
            out=out+face.cllOut[k]*delta[k];
            in=in+face.cllIn[k]*delta[k];
        }
        scalar dt=0;
        if (face.type!="isothermal")
        {
            if (mag(face.cllTemperature.energy)<VSMALL)
            {
                if (mag(out.energy+in.energy)>1e-10)
                    FatalErrorInFunction << "LBE CLL thermal increment is unrealizable." << exit(FatalError);
            }
            else dt=-(out.energy+in.energy)/face.cllTemperature.energy;
        }
        in=in+face.cllTemperature*dt;
        wallTemperature_().boundaryFieldRef()[p][f]=face.kineticState.temperature+dt;
        wallDensity_().boundaryFieldRef()[p][f]=face.kineticState.density;
        result=(face.outgoing+face.incoming+out+in)*face.area;
        return true;
    }
    const auto out=face.outgoing+linearizedOutgoingFlux(rho0_,U0_,T0_,transport_.R().value(),face.n,
        rho_[face.cell],U_[face.cell],T_[face.cell])-face.equilibrium;
    auto in=face.incoming;
    if (face.specular)
        in=in+reflectedHalfFlux(out-face.outgoing,face.n);
    else if (face.wall)
    {
        const auto state=linearDiffuseState(out,rho0_,T0_,transport_.R().value(),
            face.wallT,face.type,face.heat,face.wallU,face.n,U0_);
        in=in+linearDiffuseFlux(state,rho0_,T0_,transport_.R().value(),face.wallU,face.n,U0_)-face.reflected;
        // Eq. (39), in linearized form; preserve the kinetic quadrature offset.
        wallTemperature_().boundaryFieldRef()[p][f]=face.kineticState.temperature
            +state.temperature-face.initialPrediction.temperature;
        wallDensity_().boundaryFieldRef()[p][f]=face.kineticState.density
            +state.density-face.initialPrediction.density;
    }
    result=(out+in)*face.area;
    return true;
}
