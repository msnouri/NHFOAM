// Transport of the stratifying scalar and the density difference
// (createFields.H).  phi is the flux relative to the moving mesh.
{
    volScalarField& S = SPtr();

    const volScalarField kappaEff
    (
        "kappaEff",
        stratKappa + turbulence->nut()/stratPrt
    );

    fvScalarMatrix SEqn
    (
        fvm::ddt(S)
      + fvm::div(phi, S)
      - fvm::laplacian(kappaEff, S)
     ==
        fvOptions(S)
    );

    SEqn.relax();
    fvOptions.constrain(SEqn);
    SEqn.solve();
    fvOptions.correct(S);

    rhoPrime.primitiveFieldRef() = stratBeta*(S.primitiveField() - stratS0);
    rhoPrime.correctBoundaryConditions();
}
