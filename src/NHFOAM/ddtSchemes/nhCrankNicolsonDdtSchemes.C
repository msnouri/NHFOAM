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

#include "nhCrankNicolsonDdtScheme.H"
#include "fvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makeFvDdtTypeScheme(nhCrankNicolsonDdtScheme, scalar)
makeFvDdtTypeScheme(nhCrankNicolsonDdtScheme, vector)
makeFvDdtTypeScheme(nhCrankNicolsonDdtScheme, sphericalTensor)
makeFvDdtTypeScheme(nhCrankNicolsonDdtScheme, symmTensor)
makeFvDdtTypeScheme(nhCrankNicolsonDdtScheme, tensor)

// ************************************************************************* //
