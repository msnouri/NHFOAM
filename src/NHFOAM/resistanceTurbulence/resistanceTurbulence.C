/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | NHFOAM: non-hydrostatic sigma-layer wave model
   \\    /   O peration     |
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of NHFOAM, built on OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

\*---------------------------------------------------------------------------*/

#include "resistanceTurbulence.H"
#include "fvMatrices.H"
#include "fvmSup.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(resistanceTurbulence, 0);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fv::resistanceTurbulence::resistanceTurbulence
(
    const word& name,
    const fvMesh& mesh,
    const volScalarField::Internal& Sk,
    const volScalarField::Internal& SeLin,
    const volScalarField::Internal& SeAbs,
    const scalar Cmu,
    const scalar kMin
)
:
    option(name, typeName, dictionary(), mesh),
    Sk_(Sk),
    SeLin_(SeLin),
    SeAbs_(SeAbs),
    Cmu_(Cmu),
    kMin_(kMin)
{
    fieldNames_.setSize(3);
    fieldNames_[0] = "k";
    fieldNames_[1] = "epsilon";
    fieldNames_[2] = "omega";
    applied_.setSize(3, false);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::fv::resistanceTurbulence::addSup
(
    fvMatrix<scalar>& eqn,
    const label fieldi
)
{
    const volScalarField& psi = eqn.psi();
    const volScalarField& k = mesh_.lookupObject<volScalarField>("k");

    volScalarField::Internal rk
    (
        IOobject("rk", mesh_.time().timeName(), mesh_),
        1/max(k(), dimensionedScalar("kMin", k.dimensions(), kMin_))
    );

    if (fieldi == 0)
    {
        eqn += Sk_;
    }
    else if (fieldi == 1)
    {
        eqn += SeLin_*psi()*rk + SeAbs_;
    }
    else
    {
        // RHS c omega, c = (SeLin - Sk)/k: implicit where c < 0
        const volScalarField::Internal c((SeLin_ - Sk_)*rk);
        eqn -= fvm::SuSp(-c, psi);
        eqn += SeAbs_*rk/Cmu_;
    }
}


// ************************************************************************* //
