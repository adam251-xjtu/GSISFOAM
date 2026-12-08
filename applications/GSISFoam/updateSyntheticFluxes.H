// Re-evaluate constitutive transport on the evolving macro state while the
// kinetic departure remains fixed. Kinetic patches supply the total wall flux.
mu = gsisTransport.mu(T);
kappa = gsisTransport.kappa(T);
{
    const volTensorField gradU(fvc::grad(U));
    const volVectorField gradT(fvc::grad(T));
    sigmaNSF = -2.0*mu*dev(symm(gradU));
    qNSF = -kappa*gradT;
    computeCompactDiffusiveCorrection
    (
        mesh, mu, kappa, U, T, gradU, gradT,
        compactStressCorr, compactHeatCorr
    );
    compactStressCorr += HoTCompactStressCorr;
    compactHeatCorr += HoTCompactHeatCorr;
}
sigmaTotal = sigmaNSF + HoTSigma;
qTotal = qNSF + HoTq;

forAll(mesh.boundary(), patchi)
{
    if (U.boundaryField()[patchi].type() == "gsisKineticValue")
    {
        sigmaTotal.boundaryFieldRef()[patchi] ==
            sigmaKinetic.boundaryField()[patchi];
        qTotal.boundaryFieldRef()[patchi] ==
            qKinetic.boundaryField()[patchi];
    }
}
