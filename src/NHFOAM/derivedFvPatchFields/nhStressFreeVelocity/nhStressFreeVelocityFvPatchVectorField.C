/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | NHFOAM: non-hydrostatic free-surface wave solver
   \\    /   O peration     |
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of NHFOAM, built on OpenFOAM.

    NHFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

\*---------------------------------------------------------------------------*/

#include "nhStressFreeVelocityFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "fvcGrad.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::nhStressFreeVelocityFvPatchVectorField::
nhStressFreeVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedGradientFvPatchVectorField(p, iF),
    timeIndex_(-1)
{}


Foam::nhStressFreeVelocityFvPatchVectorField::
nhStressFreeVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    fixedGradientFvPatchVectorField(p, iF),
    timeIndex_(-1)
{
    if (dict.found("gradient"))
    {
        // the gradient of the step that wrote it holds until the next step
        gradient() = vectorField("gradient", dict, p.size());
        timeIndex_ = iF.time().timeIndex();
    }
    else
    {
        gradient() = Zero;
    }

    if (dict.found("value"))
    {
        fvPatchVectorField::operator=(vectorField("value", dict, p.size()));
    }
    else
    {
        vectorField::operator=
        (
            patchInternalField() + gradient()/patch().deltaCoeffs()
        );
    }
}


Foam::nhStressFreeVelocityFvPatchVectorField::
nhStressFreeVelocityFvPatchVectorField
(
    const nhStressFreeVelocityFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedGradientFvPatchVectorField(ptf, p, iF, mapper),
    timeIndex_(ptf.timeIndex_)
{}


Foam::nhStressFreeVelocityFvPatchVectorField::
nhStressFreeVelocityFvPatchVectorField
(
    const nhStressFreeVelocityFvPatchVectorField& ptf
)
:
    fixedGradientFvPatchVectorField(ptf),
    timeIndex_(ptf.timeIndex_)
{}


Foam::nhStressFreeVelocityFvPatchVectorField::
nhStressFreeVelocityFvPatchVectorField
(
    const nhStressFreeVelocityFvPatchVectorField& ptf,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedGradientFvPatchVectorField(ptf, iF),
    timeIndex_(ptf.timeIndex_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::nhStressFreeVelocityFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    if (timeIndex_ == this->db().time().timeIndex())
    {
        fixedGradientFvPatchVectorField::updateCoeffs();
        return;
    }
    timeIndex_ = this->db().time().timeIndex();

    const volVectorField& U =
        static_cast<const volVectorField&>(internalField());

    // grad(U) of the cells next to the surface, (grad(U))_ij = d U_j/d x_i
    const tmp<volTensorField> tgradU(fvc::grad(U));
    const tensorField gradUc
    (
        tgradU().primitiveField(),
        patch().faceCells()
    );

    const vectorField n(patch().nf());

    // (grad(U) & n)_j = n_k d U_k/d x_j: its tangential part balances that
    // of the normal derivative, so that the tangential traction vanishes
    const vectorField t(gradUc & n);
    gradient() = -(t - n*(n & t));

    fixedGradientFvPatchVectorField::updateCoeffs();
}


void Foam::nhStressFreeVelocityFvPatchVectorField::write(Ostream& os) const
{
    fixedGradientFvPatchVectorField::write(os);
    // the value as well, which a restart takes as it was
    this->writeEntry("value", os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchVectorField,
        nhStressFreeVelocityFvPatchVectorField
    );
}

// ************************************************************************* //
