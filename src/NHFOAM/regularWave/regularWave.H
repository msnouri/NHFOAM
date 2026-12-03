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
    Foam::regularWave

Description
    Target wave on constant depth for the wave-making zones, the boundary
    wavemaker (nhWaveVelocity) and the initial conditions (nhSetWaves):
    surface elevation and velocity, with an optional smooth start-up ramp.
    Four theories:

    linear (default): the Airy wave,
        eta = (H/2) cos(theta),  theta = k (x - x0).d - omega t + phase,
    with k from the linear dispersion relation.

    irregular: a sum of linear components (amplitude a_i, frequency
    omega_i, direction d_i, phase phi_i),
        eta = sum_i a_i cos(theta_i),
        u   = sum_i a_i omega_i cosh(k_i z_b)/sinh(k_i h) cos(theta_i) d_i,
        w   = sum_i a_i omega_i sinh(k_i z_b)/sinh(k_i h) sin(theta_i),
    from a JONSWAP spectrum (random phases, optional cos^{2s} directional
    spreading) or from an explicit list of components.  The spectrum is
    scaled so that the discrete components have the requested
    Hm0 = 4 sqrt(m0).

    streamFunction: a steady wave of any height from the Fourier
    approximation of Fenton (1988), whose coefficients are computed
    beforehand (validation/stream_function.py writes these entries):
        eta = sum_{j=0}^{N} E_j cos(j theta)
        u   = uMean + sum_j j k B_j cosh(j k z_b)/cosh(j k h) cos(j theta)
        w   =         sum_j j k B_j sinh(j k z_b)/cosh(j k h) sin(j theta)
    with z_b the height above the bottom and uMean the Eulerian mean current
    (the return current of a closed flume for zero mass flux).

    timeSeries: a measured record, either of the surface elevation eta(t)
    (a wave gauge, e.g. the incident gauge of a laboratory test) or of the
    displacement X(t) of a piston paddle.  The velocity is uniform over the
    depth, as in a long wave:
        eta record:    u = c eta/(h + eta),  c = sqrt(g (h + eta))
                       (velocity longWave, the relation of the NTHMP
                       benchmarks; with 'celerity' given, c is that value),
                       or u = eta sqrt(g/h) (velocity linear);
        paddle record: u = dX/dt, and eta from the same relation (used by
                       the active absorption of the boundary wavemaker),
    and w = (z_b/c) du/dt follows from continuity for a wave travelling
    along 'direction' (verticalVelocity no: w = 0).  Time derivatives are
    central differences with the step differenceStep (default: half the
    sampling interval of a table, otherwise 1 ms).  The record holds at
    'origin'; elsewhere (relaxation zones) it is shifted by the travel time
    (x - x0).d/c0, c0 = sqrt(g h) or 'celerity'.  The record is any
    Function1 of time (table, tableFile, csvFile, ...), read at the time
    t + timeShift and multiplied by 'scale'.  Outside the record a table
    keeps its first and last values, so a record should start and end at
    the still-water level (eta record) or at rest (paddle record).

    Second-order generation (secondOrder yes; linear components only):
    every pair of components (i, j), omega_i > omega_j, has a bound long
    wave at the difference frequency,
        eta2 = D a_i a_j cos(theta_i - theta_j),
    with D the interaction coefficient of Hasselmann (1962), as in SWASH
    (Rijnsdorp et al. 2014).  For two nearly equal frequencies D a_i a_j is
    the set-down -g a_i a_j (2n - 1/2)/(g h - cg^2) of Longuet-Higgins &
    Stewart (1962).  A wavemaker that leaves it out makes a free long wave
    of the opposite sign as well.  The bound wave travels with
    cb = (omega_i - omega_j)/|k_i - k_j| along k_i - k_j and its volume flux
    is cb eta2.  Part of that flux is already there, since the linear
    velocity is applied up to the moving surface (eta1 u1 at the difference
    frequency), so the depth-uniform velocity
        u2 = (cb eta2 e - [eta1 u1]_ij)/h
    is added, with w2 = (z_b/h) d(eta2)/dt.  Pairs with a component of
    k h < 0.4 are left out, as in SWASH (the expansion fails in very
    shallow water), and so are difference frequencies above
    secondOrderCutoff [Hz] if that is given.  The bound waves grow with the
    square of the ramp.  The sums over the pairs are collected per
    difference frequency at each horizontal position where the wave is
    asked for (once), so a boundary wavemaker costs little; in a wave zone
    every column keeps one complex amplitude per difference frequency.

    Return current: a linear wave applied up to the moving free surface
    carries the mass flux M = g a^2/(2 c) per component (the Stokes
    transport between trough and crest).  With returnCurrent (default yes,
    as in the boundary wavemakers of NHWAVE) the depth-uniform current
    -M/h along each component's direction is added, so that the target has
    no net mass flux, as in a closed flume.  It grows with the square of
    the ramp.

    Dictionary entries
    \verbatim
        theory          linear;     // linear | irregular | streamFunction
                                    // | timeSeries
        waveHeight      0.02;       // H [m]
        wavePeriod      2.02;       // T [s]
        depth           0.4;        // still-water depth h [m]
        direction       (1 0 0);    // propagation direction (horizontal)
        phase           0;          // [rad], optional
        rampTime        4;          // [s], optional (default 0: no ramp)
        origin          (0 0 0);    // phase origin, optional
        returnCurrent   yes;        // linear and irregular, optional
        secondOrder     no;         // irregular: bound long waves, optional
        secondOrderCutoff 0.5;      // [Hz], optional: highest difference
                                    // frequency (default: all)

        // irregular: JONSWAP spectrum ...
        Hs              0.05;       // significant wave height Hm0 [m]
        Tp              1.5;        // peak period [s]
        gamma           3.3;        // peak enhancement (1: Pierson-Moskowitz)
        nFrequencies    100;        // equally spaced in [fMin, fMax]
        fMin            0.333;      // [Hz], optional (default 0.5/Tp)
        fMax            2.0;        // [Hz], optional (default 3/Tp)
        seed            1;          // random phases, optional
        nDirections     1;          // optional (default 1: unidirectional)
        spreading       10;         // s of cos^{2s}((theta - theta0)/2)
        maxAngle        60;         // half-width of the directions [deg]
        summation       single;     // single (default): the directions
                                    // share the bin of a frequency, every
                                    // component has its own frequency;
                                    // double: all directions at every
                                    // frequency (phase-locked components)
        periodicWidth   2;          // optional: width of a periodic domain;
                                    // the directions are moved to the
                                    // nearest ones that fit it

        // ... or explicit components (instead of the spectrum)
        components
        (
            // amplitude [m]  period [s]  direction [deg]  phase [rad]
            (0.01  1.5  0   0)
            (0.005 1.2  20  1.3)
        );

        // streamFunction only
        waveNumber      1.659;      // k [1/m]
        uMean           -0.024;     // Eulerian mean current [m/s]
        etaCoeffs       (...);      // E_0 ... E_N [m]
        psiCoeffs       (...);      // B_1 ... B_N [m^2/s]

        // timeSeries only: the elevation record [m] ...
        eta
        {
            type        tableFile;  // or table, csvFile (any Function1)
            file        "$FOAM_CASE/constant/gauge4.dat";
        }
        // ... or the paddle displacement [m] (instead of eta)
        paddle
        {
            type        csvFile;
            nHeaderLine 0;
            refColumn   0;
            componentColumns (1);
            separator   " ";
            mergeSeparators yes;
            file        "$FOAM_CASE/constant/paddle.txt";
        }
        velocity        longWave;   // longWave (default) | linear
        celerity        1.5;        // [m/s], optional
        timeShift       265;        // [s], optional: record time = t + shift
        scale           1;          // optional factor on the record
        differenceStep  0.02;       // [s], optional
        verticalVelocity yes;       // optional (default yes)
    \endverbatim

    Directions of the components are measured from 'direction',
    anticlockwise seen from above.  Elevations are relative to the
    still-water level swl; velocities use z measured from swl (z - swl).

SourceFiles
    regularWave.C

\*---------------------------------------------------------------------------*/

#ifndef regularWave_H
#define regularWave_H

#include "dictionary.H"
#include "point.H"
#include "scalarField.H"
#include "vectorList.H"
#include "DynamicList.H"
#include "vectorField.H"
#include <map>
#include <utility>
#include "Function1.H"
#include "autoPtr.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class regularWave Declaration
\*---------------------------------------------------------------------------*/

class regularWave
{
    // Private data

        //- Representative height and period (Hs, Tp for irregular waves)
        scalar H_;
        scalar T_;
        scalar h_;
        scalar rampTime_;
        scalar swl_;
        scalar g_;
        vector direction_;
        point origin_;
        scalar omega_;
        scalar k_;

        //- Linear components (one for theory linear)
        scalarList amp_;
        scalarList omegas_;
        scalarList ks_;

        //- Intrinsic angular frequencies omega - k.U (omega without current)
        scalarList sigmas_;
        scalarList phases_;
        vectorList dirs_;

        //- Steady current under the waves, its start-up time and the
        //  roughness length of a logarithmic profile (0: uniform)
        vector current_;
        scalar currentRampTime_;
        scalar currentZ0_;

        //- Return current of the linear components (at full ramp)
        vector uReturn_;

        //- Second-order bound long waves of the pairs of components
        bool secondOrder_;

        //- All components travel along one direction
        bool oneDirection_;

        //- Per pair: bin of its difference frequency, amplitude of the
        //  bound elevation (with its sign), difference of the wave-number
        //  vectors and of the phases, amplitude of the velocity to add
        labelList pairBin_;
        scalarList pairEta_;
        vectorList pairDk_;
        scalarList pairPhase_;
        vectorList pairU_;

        //- Difference frequencies (angular) of the bins
        scalarList binOmega_;

        //- Complex amplitudes of the bins at the positions asked for so
        //  far (elevation and velocity), and cos and sin of the bins at
        //  the last time
        mutable std::map<std::pair<long long, long long>, label> boundPos_;
        mutable DynamicList<scalarField> etaRe_;
        mutable DynamicList<scalarField> etaIm_;
        mutable DynamicList<vectorField> uRe_;
        mutable DynamicList<vectorField> uIm_;
        mutable scalar boundTime_;
        mutable scalarField binCos_;
        mutable scalarField binSin_;

        //- Stream-function wave (Fenton 1988)
        bool streamFunction_;
        scalar uMean_;
        scalar phase_;
        scalarList E_;
        scalarList B_;

        //- Time series (theory timeSeries)
        bool timeSeries_;

        //- Record of the paddle displacement (otherwise of the elevation)
        bool paddle_;

        //- Elevation or paddle displacement against the record time
        autoPtr<Function1<scalar>> series_;

        //- Records at stations along the boundary (nesting): elevation,
        //  velocity components along x and y (optional), positions and
        //  the coordinate of each station along their line
        PtrList<Function1<scalar>> stEta_;
        PtrList<Function1<scalar>> stU_;
        PtrList<Function1<scalar>> stV_;
        List<point> stPos_;
        scalarList stS_;
        vector stAxis_;

        //- Vertical profile of the recorded velocity: wave number of the
        //  cosh profile (0: uniform), its phase speed, and the level of
        //  the record as a fraction of the depth (-1..0; 1: depth mean)
        scalar profileK_;
        scalar profileC_;
        scalar recordLevel_;

        //- Linear relation u = eta sqrt(g/h) (otherwise the long-wave one)
        bool linearRelation_;

        //- Celerity of the long-wave relation (0: sqrt(g (h + eta)))
        scalar celerity_;

        //- Record time = t + timeShift_; factor on the record
        scalar timeShift_;
        scalar scale_;

        //- Step of the central differences in time
        scalar dtDiff_;

        //- Vertical velocity from continuity (otherwise zero)
        bool verticalVelocity_;


    // Private Member Functions

        //- Set up the pairs of the bound long waves
        void setSecondOrder(const dictionary& dict);

        //- Index of the horizontal position of x among the positions of
        //  the bound long waves (computed at the first call)
        label boundPosition(const point& x) const;

        //- Bound long waves at x and t, without the ramp: elevation, its
        //  time derivative and the depth-uniform velocity to add
        void bound
        (
            const point& x,
            const scalar t,
            scalar& eta2,
            scalar& detadt,
            vector& u2
        ) const;

        //- Phase of the stream-function wave at x and t
        scalar theta(const point& x, const scalar t) const;

        //- Record time at x for the model time t (time series)
        scalar recordTime(const point& x, const scalar t) const;

        //- Depth-uniform velocity from the elevation (long-wave relation)
        scalar velocityFromEta(const scalar eta) const;

        //- Elevation from the depth-uniform velocity (its inverse)
        scalar etaFromVelocity(const scalar u) const;

        //- Elevation of the time series at the record time tau
        scalar seriesEta(const scalar tau) const;

        //- Depth-uniform velocity of the time series at the record time tau
        scalar seriesVelocity(const scalar tau) const;

        //- Stations on both sides of x and the weight of the second
        void stationWeights
        (
            const point& x,
            label& i0,
            label& i1,
            scalar& w1
        ) const;

        //- Record time, elevation and horizontal velocity of the records
        //  at stations for the point x and the model time t (+ dt)
        void stationValues
        (
            const point& x,
            const scalar t,
            scalar& eta,
            vector& u
        ) const;

        //- Factor on the recorded horizontal velocity at the height zb
        //  above the bottom, and its integral from the bottom to zb
        scalar profileFactor(const scalar zb) const;
        scalar profileIntegral(const scalar zb) const;

        //- Factor of the current profile, averaged over the heights z1..z2
        //  above the bottom
        scalar currentProfile(const scalar z1, const scalar z2) const;


public:

    // Constructors

        //- Construct from dictionary, gravity magnitude and still-water level
        regularWave(const dictionary& dict, const scalar g, const scalar swl);


    // Static Functions

        //- Wave number from the linear dispersion relation
        static scalar waveNumber
        (
            const scalar omega,
            const scalar h,
            const scalar g
        );

        //- JONSWAP spectral shape (not normalised) at frequency f [Hz]
        static scalar jonswapShape
        (
            const scalar f,
            const scalar Tp,
            const scalar gamma
        );


    // Member Functions

        //- Wave number of the (peak) wave
        scalar k() const
        {
            return k_;
        }

        //- Angular frequency of the (peak) wave
        scalar omega() const
        {
            return omega_;
        }

        scalar depth() const
        {
            return h_;
        }

        //- Phase speed of the (peak) wave: omega/k, or for a time series
        //  the celerity of its long-wave relation (sqrt(g h) by default)
        scalar phaseSpeed() const;

        //- Number of linear components (0 for the stream-function wave)
        label nComponents() const
        {
            return amp_.size();
        }

        //- Wave number of a component of angular frequency omega on a
        //  current of speed U along its direction:
        //  (omega - k U)^2 = g k tanh(k h); negative if the wave is blocked
        static scalar waveNumber
        (
            const scalar omega,
            const scalar h,
            const scalar g,
            const scalar U
        );

        //- Steady current at the height zb above the bottom (averaged over
        //  z1..z2 in the second form), with its start-up ramp
        vector current(const scalar t, const scalar z1, const scalar z2) const;

        const vector& currentValue() const
        {
            return current_;
        }

        //- Return current at full ramp
        const vector& returnCurrent() const
        {
            return uReturn_;
        }

        //- Start-up ramp factor (0 to 1)
        scalar ramp(const scalar t) const;

        //- Surface elevation above the still-water level
        scalar eta(const point& x, const scalar t) const;

        //- Velocity at position x (z of x is used for the vertical profile)
        vector velocity(const point& x, const scalar t) const;

        //- Velocity at the horizontal position of x, averaged over the
        //  levels zLow..zHigh (the profile of each component integrated
        //  exactly, so that the flux through a layer is that of the wave)
        vector velocity
        (
            const point& x,
            const scalar t,
            const scalar zLow,
            const scalar zHigh
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
