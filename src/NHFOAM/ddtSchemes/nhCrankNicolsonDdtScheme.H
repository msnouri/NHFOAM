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
    Foam::fv::nhCrankNicolsonDdtScheme

Description
    OpenFOAM's Crank-Nicolson ddt scheme with two changes for NHFOAM.

    1. The coefficient of the ddt flux correction (ddtPhiCoeff) is a second
       entry, as the backward scheme takes it:

           ddtSchemes { default nhCrankNicolson 1 1; }

       The first number is the off-centring coefficient psi (1: trapezoidal
       rule, no damping of linear waves; 0: Euler), the second the
       ddtPhiCoeff.  Without it OpenFOAM limits the ddt flux correction,
       which damps waves.

    2. The fields that hold the rates of the last time level (ddt0(U),
       ddtCorrDdt0(U), meshPhiCN_0, ...) are marked as evaluated after every
       call.  The scheme of OpenFOAM v1912 tells by the time index of
       these fields whether they belong to the present step, and that index
       is no longer set when a field without old-time levels is assigned
       (GeometricField::storeOldTimes).  The rates are then evaluated again
       at every call within a step: with psi = 1 the rate of the ddt flux
       correction alternates between its value and zero from one pressure
       corrector to the next, that of the mesh flux with every call of
       fvc::meshPhi, and that of ddt(U) with every outer corrector.

    The free surface of NHFOAM follows with
        d(eta)/dt^{n+1} = (1 + psi)(eta^{n+1} - eta^n)/dt - psi d(eta)/dt^n.

SourceFiles
    nhCrankNicolsonDdtSchemes.C

\*---------------------------------------------------------------------------*/

#ifndef nhCrankNicolsonDdtScheme_H
#define nhCrankNicolsonDdtScheme_H

#include "CrankNicolsonDdtScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{

/*---------------------------------------------------------------------------*\
                  Class nhCrankNicolsonDdtScheme Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class nhCrankNicolsonDdtScheme
:
    public CrankNicolsonDdtScheme<Type>
{
    // Private Member Functions

        typedef GeometricField<Type, fvPatchField, volMesh> volFieldType;
        typedef GeometricField<Type, fvsPatchField, surfaceMesh>
            surfaceFieldType;

        //- Mark a rate of the last time level as evaluated in this step
        template<class GeoField>
        void markField(const word& name) const
        {
            const fvMesh& mesh = this->mesh();

            if (mesh.objectRegistry::template foundObject<GeoField>(name))
            {
                mesh.objectRegistry::template lookupObjectRef<GeoField>
                (
                    name
                ).timeIndex() = mesh.time().timeIndex();
            }
        }

        void mark(const word& name) const
        {
            markField<volFieldType>(name);
            markField<surfaceFieldType>(name);
            markField<surfaceScalarField>(name);
        }


public:

    //- Runtime type information
    TypeName("nhCrankNicolson");

    typedef typename ddtScheme<Type>::fluxFieldType fluxFieldType;


    // Constructors

        //- Construct from mesh and Istream: psi [ddtPhiCoeff]
        nhCrankNicolsonDdtScheme(const fvMesh& mesh, Istream& is)
        :
            CrankNicolsonDdtScheme<Type>(mesh, is)
        {
            if (is.good() && !is.eof())
            {
                is >> this->ddtPhiCoeff_;
            }
        }


    // Member Functions

        virtual tmp<volFieldType> fvcDdt(const dimensioned<Type>& dt)
        {
            tmp<volFieldType> t(CrankNicolsonDdtScheme<Type>::fvcDdt(dt));
            mark("ddt0(" + dt.name() + ')');
            return t;
        }

        virtual tmp<volFieldType> fvcDdt(const volFieldType& vf)
        {
            tmp<volFieldType> t(CrankNicolsonDdtScheme<Type>::fvcDdt(vf));
            mark("ddt0(" + vf.name() + ')');
            return t;
        }

        virtual tmp<volFieldType> fvcDdt
        (
            const dimensionedScalar& rho,
            const volFieldType& vf
        )
        {
            tmp<volFieldType> t
            (
                CrankNicolsonDdtScheme<Type>::fvcDdt(rho, vf)
            );
            mark("ddt0(" + rho.name() + ',' + vf.name() + ')');
            return t;
        }

        virtual tmp<volFieldType> fvcDdt
        (
            const volScalarField& rho,
            const volFieldType& vf
        )
        {
            tmp<volFieldType> t
            (
                CrankNicolsonDdtScheme<Type>::fvcDdt(rho, vf)
            );
            mark("ddt0(" + rho.name() + ',' + vf.name() + ')');
            return t;
        }

        virtual tmp<volFieldType> fvcDdt
        (
            const volScalarField& alpha,
            const volScalarField& rho,
            const volFieldType& vf
        )
        {
            tmp<volFieldType> t
            (
                CrankNicolsonDdtScheme<Type>::fvcDdt(alpha, rho, vf)
            );
            mark
            (
                "ddt0(" + alpha.name() + ',' + rho.name() + ','
              + vf.name() + ')'
            );
            return t;
        }

        virtual tmp<fvMatrix<Type>> fvmDdt(const volFieldType& vf)
        {
            tmp<fvMatrix<Type>> t(CrankNicolsonDdtScheme<Type>::fvmDdt(vf));
            mark("ddt0(" + vf.name() + ')');
            return t;
        }

        virtual tmp<fvMatrix<Type>> fvmDdt
        (
            const dimensionedScalar& rho,
            const volFieldType& vf
        )
        {
            tmp<fvMatrix<Type>> t
            (
                CrankNicolsonDdtScheme<Type>::fvmDdt(rho, vf)
            );
            mark("ddt0(" + rho.name() + ',' + vf.name() + ')');
            return t;
        }

        virtual tmp<fvMatrix<Type>> fvmDdt
        (
            const volScalarField& rho,
            const volFieldType& vf
        )
        {
            tmp<fvMatrix<Type>> t
            (
                CrankNicolsonDdtScheme<Type>::fvmDdt(rho, vf)
            );
            mark("ddt0(" + rho.name() + ',' + vf.name() + ')');
            return t;
        }

        virtual tmp<fvMatrix<Type>> fvmDdt
        (
            const volScalarField& alpha,
            const volScalarField& rho,
            const volFieldType& vf
        )
        {
            tmp<fvMatrix<Type>> t
            (
                CrankNicolsonDdtScheme<Type>::fvmDdt(alpha, rho, vf)
            );
            mark
            (
                "ddt0(" + alpha.name() + ',' + rho.name() + ','
              + vf.name() + ')'
            );
            return t;
        }

        virtual tmp<fluxFieldType> fvcDdtUfCorr
        (
            const volFieldType& U,
            const surfaceFieldType& Uf
        )
        {
            tmp<fluxFieldType> t
            (
                CrankNicolsonDdtScheme<Type>::fvcDdtUfCorr(U, Uf)
            );
            mark("ddtCorrDdt0(" + U.name() + ')');
            mark("ddtCorrDdt0(" + Uf.name() + ')');
            return t;
        }

        virtual tmp<fluxFieldType> fvcDdtPhiCorr
        (
            const volFieldType& U,
            const fluxFieldType& phi
        )
        {
            tmp<fluxFieldType> t
            (
                CrankNicolsonDdtScheme<Type>::fvcDdtPhiCorr(U, phi)
            );
            mark("ddtCorrDdt0(" + U.name() + ')');
            mark("ddtCorrDdt0(" + phi.name() + ')');
            return t;
        }

        virtual tmp<fluxFieldType> fvcDdtUfCorr
        (
            const volScalarField& rho,
            const volFieldType& U,
            const surfaceFieldType& Uf
        )
        {
            tmp<fluxFieldType> t
            (
                CrankNicolsonDdtScheme<Type>::fvcDdtUfCorr(rho, U, Uf)
            );
            mark("ddtCorrDdt0(" + rho.name() + ',' + U.name() + ')');
            mark("ddtCorrDdt0(" + U.name() + ')');
            mark("ddtCorrDdt0(" + Uf.name() + ')');
            return t;
        }

        virtual tmp<fluxFieldType> fvcDdtPhiCorr
        (
            const volScalarField& rho,
            const volFieldType& U,
            const fluxFieldType& phi
        )
        {
            tmp<fluxFieldType> t
            (
                CrankNicolsonDdtScheme<Type>::fvcDdtPhiCorr(rho, U, phi)
            );
            mark("ddtCorrDdt0(" + rho.name() + ',' + U.name() + ')');
            mark("ddtCorrDdt0(" + U.name() + ')');
            mark("ddtCorrDdt0(" + phi.name() + ')');
            return t;
        }

        virtual tmp<surfaceScalarField> meshPhi(const volFieldType& vf)
        {
            tmp<surfaceScalarField> t
            (
                CrankNicolsonDdtScheme<Type>::meshPhi(vf)
            );
            markField<surfaceScalarField>("meshPhiCN_0");
            return t;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
