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

Class
    Foam::nhStressFreeVelocityFvPatchVectorField

Description
    Free surface without tangential stress.  The viscous and turbulent
    traction on the surface, nu [(n & grad(U)) + (grad(U) & n)], has no
    tangential part:

        (I - n n) & dU/dn = -(I - n n) & (grad(U) & n),

    with grad(U) of the adjacent cell, and the normal component of the
    velocity keeps a zero normal gradient.  The gradient is computed once
    per time step, at the first update of the step, from the fields of the
    end of the last step, and written with the value of the patch, so that a
    restart continues the run exactly.  The default zero gradient sets the
    first term to zero and leaves the second, the gradient of the normal
    velocity along the surface, which the momentum equation keeps through
    its transpose term.  Derakhti et al. (2016a, Ocean Modelling 106,
    121-130) found that the surface condition du/dsigma = 0 of the original
    NHWAVE, with sigma-transformed diffusion terms that were not complete,
    acted as a source of vorticity at the bore fronts (README 6.42).

    Usage
    \verbatim
    surface
    {
        type            nhStressFreeVelocity;
        value           uniform (0 0 0);
    }
    \endverbatim

SourceFiles
    nhStressFreeVelocityFvPatchVectorField.C

\*---------------------------------------------------------------------------*/

#ifndef nhStressFreeVelocityFvPatchVectorField_H
#define nhStressFreeVelocityFvPatchVectorField_H

#include "fvPatchFields.H"
#include "fixedGradientFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
            Class nhStressFreeVelocityFvPatchVectorField Declaration
\*---------------------------------------------------------------------------*/

class nhStressFreeVelocityFvPatchVectorField
:
    public fixedGradientFvPatchVectorField
{
    // Private Data

        //- Time index of the last update of the gradient
        label timeIndex_;


public:

    //- Runtime type information
    TypeName("nhStressFreeVelocity");


    // Constructors

        //- Construct from patch and internal field
        nhStressFreeVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        nhStressFreeVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping onto a new patch
        nhStressFreeVelocityFvPatchVectorField
        (
            const nhStressFreeVelocityFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Copy construct
        nhStressFreeVelocityFvPatchVectorField
        (
            const nhStressFreeVelocityFvPatchVectorField&
        );

        //- Copy construct setting internal field reference
        nhStressFreeVelocityFvPatchVectorField
        (
            const nhStressFreeVelocityFvPatchVectorField&,
            const DimensionedField<vector, volMesh>&
        );

        //- Return a clone
        virtual tmp<fvPatchVectorField> clone() const
        {
            return tmp<fvPatchVectorField>
            (
                new nhStressFreeVelocityFvPatchVectorField(*this)
            );
        }

        //- Return a clone setting internal field reference
        virtual tmp<fvPatchVectorField> clone
        (
            const DimensionedField<vector, volMesh>& iF
        ) const
        {
            return tmp<fvPatchVectorField>
            (
                new nhStressFreeVelocityFvPatchVectorField(*this, iF)
            );
        }


    // Member Functions

        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Write the gradient and the value
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
