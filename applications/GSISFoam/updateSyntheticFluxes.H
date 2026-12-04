// Re-evaluate constitutive transport on the evolving macro state while the
// kinetic departure remains fixed. Kinetic patches supply the total wall flux.
mu = gsisTransport.mu(T);
kappa = gsisTransport.kappa(T);
sigmaNSF = -2.0*mu*dev(symm(fvc::grad(U)));
qNSF = -kappa*fvc::grad(T);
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
