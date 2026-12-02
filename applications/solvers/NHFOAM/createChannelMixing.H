// Eddy viscosity of an open-channel flow (NHFOAMProperties: channelMixing),
// the profile of van Rijn (1984, 1986) for flows with suspended sediment:
//
//     nu_c = kappa u* z (1 - z/D)    for z < D/2
//          = kappa u* D/4            above           (profile parabolicConstant)
//
// with z above the bed, the depth D and the friction velocity u* of each
// column from the log law at its bottom cell, u* = kappa u_1/ln(30 z_1/ks).
// It mixes momentum next to the viscosity of the turbulence model, and
// sediment with the factor beta = 1 + 2 (w_s/u*)^2 <= betaMax of van Rijn
// (createSediment.H). The bed stress itself comes from bottomFriction.
//
//     channelMixing
//     {
//         ks          0.025;              // roughness of the bed [m]
//         // profile  parabolicConstant;  or parabolic
//     }

const bool channelMixing(nhProperties.found("channelMixing"));
const dictionary chDict(nhProperties.subOrEmptyDict("channelMixing"));
const scalar chKs(chDict.getOrDefault<scalar>("ks", 0.01));
const bool chParabolic
(
    chDict.getOrDefault<word>("profile", "parabolicConstant") == "parabolic"
);

volScalarField nuChannel
(
    IOobject
    (
        "nuChannel",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        channelMixing ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar(sqr(dimLength)/dimTime, Zero),
    zeroGradientFvPatchScalarField::typeName
);

// Friction velocity of the columns (total roughness)
scalarField chUstar(columns.nColumns(), 0);

if (channelMixing)
{
    Info<< "Channel mixing: " << (chParabolic ? "parabolic" : "parabolic-constant")
        << " eddy viscosity, bed roughness " << chKs << " m" << nl << endl;
}
