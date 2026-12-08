gsisTransport.updateTransportFields(T, mu, kappa);
{
    tmp<volTensorField> tGradU;
    tmp<volVectorField> tGradT;
    const volTensorField* gradUPtr = nullptr;
    const volVectorField* gradTPtr = nullptr;
    if (luSgsMacroPtr.valid() && luSgsMacroPtr->canUseFastGradients())
    {
        luSgsMacroPtr->computeFastGradients(U, T, gradUPtr, gradTPtr);
    }
    else
    {
        tGradU = fvc::grad(U);
        tGradT = fvc::grad(T);
        gradUPtr = &tGradU();
        gradTPtr = &tGradT();
    }
    const volTensorField& gradU = *gradUPtr;
    const volVectorField& gradT = *gradTPtr;

    const scalarField& muIn = mu.primitiveField();
    const scalarField& kapIn = kappa.primitiveField();
    const tensorField& gUIn = gradU.primitiveField();
    const vectorField& gTIn = gradT.primitiveField();
    const symmTensorField& hotSigIn = HoTSigma.primitiveField();
    const vectorField& hotQIn = HoTq.primitiveField();

    symmTensorField& sigNsfIn = sigmaNSF.primitiveFieldRef();
    vectorField& qNsfIn = qNSF.primitiveFieldRef();
    symmTensorField& sigTotIn = sigmaTotal.primitiveFieldRef();
    vectorField& qTotIn = qTotal.primitiveFieldRef();

    const label nCells = muIn.size();
    const auto fillCells = [&](const label c0, const label c1)
    {
        for (label c = c0; c < c1; ++c)
        {
            const symmTensor s = (-2.0*muIn[c])*dev(symm(gUIn[c]));
            const vector qv = (-kapIn[c])*gTIn[c];
            sigNsfIn[c] = s;
            qNsfIn[c] = qv;
            sigTotIn[c] = s + hotSigIn[c];
            qTotIn[c] = qv + hotQIn[c];
        }
    };

    auto& pool = gsisThreadPool::instance();
    if (pool.nThreads() > 1 && nCells >= 2048)
    {
        pool.parallelFor
        (
            0, nCells, 1024,
            [&](const label, const label c0, const label c1)
            {
                fillCells(c0, c1);
            }
        );
    }
    else
    {
        fillCells(0, nCells);
    }

    forAll(mesh.boundary(), patchi)
    {
        const scalarField& mup = mu.boundaryField()[patchi];
        const scalarField& kapp = kappa.boundaryField()[patchi];
        const tensorField& gUp = gradU.boundaryField()[patchi];
        const vectorField& gTp = gradT.boundaryField()[patchi];
        const symmTensorField& hotSigP = HoTSigma.boundaryField()[patchi];
        const vectorField& hotQP = HoTq.boundaryField()[patchi];

        symmTensorField& sigNsfP = sigmaNSF.boundaryFieldRef()[patchi];
        vectorField& qNsfP = qNSF.boundaryFieldRef()[patchi];
        symmTensorField& sigTotP = sigmaTotal.boundaryFieldRef()[patchi];
        vectorField& qTotP = qTotal.boundaryFieldRef()[patchi];

        const bool isKinetic =
            (U.boundaryField()[patchi].type() == "gsisKineticValue");
        const symmTensorField* sigKinP =
            isKinetic ? &sigmaKinetic.boundaryField()[patchi] : nullptr;
        const vectorField* qKinP =
            isKinetic ? &qKinetic.boundaryField()[patchi] : nullptr;

        forAll(mup, pf)
        {
            const symmTensor s = (-2.0*mup[pf])*dev(symm(gUp[pf]));
            const vector qv = (-kapp[pf])*gTp[pf];
            sigNsfP[pf] = s;
            qNsfP[pf] = qv;
            if (isKinetic)
            {
                sigTotP[pf] = (*sigKinP)[pf];
                qTotP[pf] = (*qKinP)[pf];
            }
            else
            {
                sigTotP[pf] = s + hotSigP[pf];
                qTotP[pf] = qv + hotQP[pf];
            }
        }
    }

    computeCompactDiffusiveCorrection
    (
        mesh, mu, kappa, U, T, gradU, gradT,
        compactStressCorr, compactHeatCorr
    );

    // In-place add frozen HoT compact corrections without temporary fields
    vectorField& csIn = compactStressCorr.primitiveFieldRef();
    const vectorField& hcsIn = HoTCompactStressCorr.primitiveField();
    scalarField& chIn = compactHeatCorr.primitiveFieldRef();
    const scalarField& hchIn = HoTCompactHeatCorr.primitiveField();
    forAll(csIn, f)
    {
        csIn[f] += hcsIn[f];
        chIn[f] += hchIn[f];
    }
    forAll(mesh.boundary(), patchi)
    {
        vectorField& csp = compactStressCorr.boundaryFieldRef()[patchi];
        const vectorField& hcsp = HoTCompactStressCorr.boundaryField()[patchi];
        scalarField& chp = compactHeatCorr.boundaryFieldRef()[patchi];
        const scalarField& hchp = HoTCompactHeatCorr.boundaryField()[patchi];
        forAll(csp, pf)
        {
            csp[pf] += hcsp[pf];
            chp[pf] += hchp[pf];
        }
    }
}
