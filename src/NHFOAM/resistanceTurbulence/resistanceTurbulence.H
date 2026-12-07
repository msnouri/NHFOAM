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

Class
    Foam::fv::resistanceTurbulence

Description
    Turbulence made by stems and stones: sources in the k equation and in
    the epsilon or omega equation of a RAS model, set up by the solver for
    the vegetation and porosity regions of NHFOAMProperties.

    The solver gives three fields per cell:
        Sk      source of k                                 [m2/s3]
        SeLin   source of epsilon divided by epsilon/k      [m2/s3]
        SeAbs   source of epsilon that does not scale with it [m2/s4]
    so that
        Dk/Dt   = ... + Sk
        Deps/Dt = ... + SeLin eps/k + SeAbs.

    Stems (Ma et al. 2013, after Lopez & Garcia 2001) give
        Sk = Cfk Pv,  SeLin = Cfe Pv,  Pv = b |U|^3,
    the work of the drag.  Stones (Hsu et al. 2002, Nakayama & Kuwahara
    1999, as in Ma et al. 2014) give
        Sk = eps_inf,  SeAbs = C2 eps_inf^2/k_inf,
    which hold k and epsilon at k_inf and eps_inf in a uniform flow
    through rubble.

    A k-omega model (omega = eps/(Cmu k)) gets the same sources through
        Domega/Dt = ... + (SeLin - Sk) omega/k + SeAbs/(Cmu k),
    with the first term implicit where it is a sink.

SourceFiles
    resistanceTurbulence.C

\*---------------------------------------------------------------------------*/

#ifndef resistanceTurbulence_H
#define resistanceTurbulence_H

#include "fvOption.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{

class resistanceTurbulence
:
    public option
{
    // Private data

        const volScalarField::Internal& Sk_;
        const volScalarField::Internal& SeLin_;
        const volScalarField::Internal& SeAbs_;

        //- Cmu of omega = eps/(Cmu k)
        const scalar Cmu_;

        //- Lower bound of k in eps/k and omega/k
        const scalar kMin_;


public:

    //- Runtime type information
    TypeName("resistanceTurbulence");


    // Constructors

        resistanceTurbulence
        (
            const word& name,
            const fvMesh& mesh,
            const volScalarField::Internal& Sk,
            const volScalarField::Internal& SeLin,
            const volScalarField::Internal& SeAbs,
            const scalar Cmu = 0.09,
            const scalar kMin = 1e-10
        );


    //- Destructor
    virtual ~resistanceTurbulence() = default;


    // Member Functions

        //- k and one of epsilon and omega: no warning for the other
        virtual void checkApplied() const
        {}

        virtual void addSup(fvMatrix<scalar>& eqn, const label fieldi);

        virtual bool read(const dictionary&)
        {
            return true;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
