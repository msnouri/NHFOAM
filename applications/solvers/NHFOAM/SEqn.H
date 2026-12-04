// Transport of the stratifying scalars and the density difference
// (createFields.H).  phi is the flux relative to the moving mesh.
{
    forAll(stratFields, i)
    {
        volScalarField& S = stratFields[i];

        const volScalarField kappaEff
        (
            "kappaEff",
            dimensionedScalar("kappa", dimViscosity, stratKappa[i])
          + turbulence->nut()/stratPrt[i]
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
    }

    #include "updateDensity.H"
}
