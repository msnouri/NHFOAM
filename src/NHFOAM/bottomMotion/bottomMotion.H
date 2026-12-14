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
    Foam::bottomMotion

Description
    Prescribed vertical displacement of the bottom, zb = zb0 + dz(x, y, t),
    for tsunami generation by seabed deformation or solid slides.

    Optional sub-dictionary bottomMotion of constant/NHFOAMProperties.

    type uplift: a horizontal box raised (or lowered) by 'amplitude'
    \verbatim
    bottomMotion
    {
        type        uplift;
        min         (-0.305 -1 0);      // box corners (z ignored)
        max         ( 0.305  1 0);
        edgeWidth   0;                  // optional smooth (cosine) edge [m]
        amplitude   0.005;              // final displacement, + up [m]
        history     exponential;        // exponential | halfCosine | linear
        riseTime    0.2;                // exponential: dz = a(1 - exp(-1.11 t/riseTime))
                                        //   (Hammack 1973: 2/3 of the motion at riseTime)
                                        // halfCosine, linear: duration of the motion
    }
    \endverbatim

    type slide: rigid quasi-Gaussian solid slide moving down a plane slope
    (Grilli & Watts 2005; Enet & Grilli 2007), added on top of the initial
    bathymetry:
        dz = T/(1 - eps) [sech(kb xi) sech(kw chi) - eps]+ / cos(theta)
        kb = 2C/b, kw = 2C/w, C = acosh(1/eps)
    with xi along the slope from the slide centre and chi across it, and the
    law of motion s(t) = s0 ln(cosh(t/t0)), s0 = ut^2/a0, t0 = ut/a0.
    \verbatim
    bottomMotion
    {
        type        slide;
        centre      (0.551 0 0);        // initial centre (horizontal)
        direction   (1 0 0);            // horizontal downslope direction
        slopeAngle  15;                 // [deg]
        thickness   0.082;              // T [m]
        length      0.395;              // b [m]
        width       0.680;              // w [m]; <= 0 for a 2D slide
        epsilon     0.717;              // optional
        terminalVelocity     1.70;      // ut [m/s]
        initialAcceleration  1.21;      // a0 [m/s2]
        // stopDistance      2.1;       // the slide is brought to rest at
        // stopLength        0.1;       //   this distance along the slope,
        //                              //   over stopLength (default: never)
    }
    \endverbatim

    type file: a vertical displacement read from files, for slides that
    deform (the slide thickness of a granular or viscous slide model) or a
    seabed deformation of any shape. The displacement is added to the
    bottom of the mesh, as for the other types, so a slide is given by its
    vertical thickness above the bed of the mesh.
    \verbatim
    bottomMotion
    {
        type        file;
        directory   "constant/bottomMotion";    // relative to the case
        timeInterpolation  pchip;               // pchip (default) | linear
    }
    \endverbatim
    The directory holds plain text files of numbers separated by blanks,
    commas or line breaks (lines that start with # are skipped):
      - x: the grid in x, nx increasing values [m]
      - y: optional, the grid in y, ny increasing values [m]; without it,
        or with one value, the displacement does not depend on y
      - times: the times of the records, increasing [s]
      - 0, 1, 2, ...: one record per time, nx*ny values with x running
        fastest (ny lines of nx values) [m, + up]
    The records are interpolated bilinearly in x and y, and in time by
    piecewise cubic Hermite polynomials with the slopes of Fritsch &
    Butland (1984) and one-sided end slopes, as SciPy's PchipInterpolator
    (pchip: the bed velocity is continuous and the displacement stays
    within the values of the records), or linearly. Before the first
    time the first record holds, and after the last time the last one.
    Outside the grid the displacement is zero. The records are read when
    the time reaches them, and those behind are released.

SourceFiles
    bottomMotion.C

\*---------------------------------------------------------------------------*/

#ifndef bottomMotion_H
#define bottomMotion_H

#include "dictionary.H"
#include "vectorField.H"
#include "point.H"
#include "fileName.H"
#include "PtrList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class bottomMotion Declaration
\*---------------------------------------------------------------------------*/

class bottomMotion
{
public:

    enum motionType { NONE, UPLIFT, SLIDE, FILE };


private:

    // Private data

        motionType type_;

        // Uplift
        point min_;
        point max_;
        scalar edgeWidth_;
        scalar amplitude_;
        word history_;
        scalar riseTime_;

        // Slide
        point centre0_;
        vector dir_;
        scalar theta_;
        scalar T_;
        scalar b_;
        scalar w_;
        scalar eps_;
        scalar ut_;
        scalar a0_;
        scalar stopDistance_;
        scalar stopLength_;

        // File
        fileName dataDir_;
        bool pchip_;
        scalarField fx_;
        scalarField fy_;
        scalarField ft_;
        mutable PtrList<scalarField> records_;
        mutable bool edgeWarned_;


    // Private Member Functions

        //- Time factor of the uplift (0 to 1)
        scalar upliftHistory(const scalar t) const;

        //- Horizontal shape factor of the uplift box (0 to 1)
        scalar upliftShape(const point& x) const;

        //- Displacement of the slide centre along the slope
        scalar slideDistance(const scalar t) const;

        //- Record k of the file type, read when first needed
        const scalarField& record(const label k) const;

        //- Release the records outside [lo, hi]
        void releaseRecords(const label lo, const label hi) const;

        //- Bilinear value of a record at a horizontal position (zero
        //  outside the grid)
        scalar gridValue(const scalarField& f, const point& x) const;

        //- Displacement of the file type at a position and time
        scalar fileDisplacement(const point& x, const scalar t) const;


public:

    // Constructors

        //- Construct from the NHFOAM dictionary (optional sub-dictionary
        //  bottomMotion) and the case directory, the root of a relative
        //  directory of the file type
        explicit bottomMotion
        (
            const dictionary& nhDict,
            const fileName& caseDir = fileName::null
        );


    // Member Functions

        bool active() const
        {
            return type_ != NONE;
        }

        //- Vertical bottom displacement at a horizontal position and time
        scalar displacement(const point& x, const scalar t) const;

        //- Displacement at a list of horizontal positions
        tmp<scalarField> displacement
        (
            const vectorField& x,
            const scalar t
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
