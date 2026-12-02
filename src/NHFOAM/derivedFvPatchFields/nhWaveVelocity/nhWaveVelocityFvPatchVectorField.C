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

#include "nhWaveVelocityFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include <map>
#include <cmath>
#include "volFields.H"
#include "gravityMeshObject.H"
#include "IOdictionary.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::nhWaveVelocityFvPatchVectorField::nhWaveVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(p, iF),
    waveDict_(),
    activeAbsorption_(true),
    absorptionMode_("shallow"),
    absorptionCelerity_(0),
    swlGiven_(false),
    swl_(0),
    etaName_("eta"),
    layerAverage_(false),
    localDepth_(false),
    fixedDischarge_(false),
    dryDepth_(0),
    zbFace_(),
    meanLevelTime_(0),
    meanLevel_(0),
    meanLevelIndex_(-1),
    wavePtr_(nullptr),
    gMag_(0)
{}


Foam::nhWaveVelocityFvPatchVectorField::nhWaveVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchVectorField(p, iF, dict, false),
    waveDict_(dict.subDict("wave")),
    activeAbsorption_(dict.getOrDefault<bool>("activeAbsorption", true)),
    absorptionMode_("shallow"),
    absorptionCelerity_(0),
    swlGiven_(dict.found("stillWaterLevel")),
    swl_(dict.getOrDefault<scalar>("stillWaterLevel", 0)),
    etaName_(dict.getOrDefault<word>("eta", "eta")),
    layerAverage_(dict.getOrDefault<bool>("layerAverage", false)),
    localDepth_(dict.getOrDefault<bool>("localDepth", false)),
    fixedDischarge_(dict.getOrDefault<bool>("fixedDischarge", false)),
    dryDepth_(dict.getOrDefault<scalar>("dryDepth", 0)),
    zbFace_(),
    meanLevelTime_(dict.getOrDefault<scalar>("meanLevelTime", 0)),
    meanLevel_(dict.getOrDefault<scalar>("meanLevel", 0)),
    meanLevelIndex_(-1),
    wavePtr_(nullptr),
    gMag_(0)
{
    if (dict.found("absorptionCelerity"))
    {
        ITstream& is = dict.lookup("absorptionCelerity");
        const token tok(is);

        if (tok.isWord())
        {
            absorptionMode_ = tok.wordToken();
        }
        else if (tok.isNumber())
        {
            absorptionMode_ = "value";
            absorptionCelerity_ = tok.number();
        }

        if
        (
            absorptionMode_ != "shallow"
         && absorptionMode_ != "wave"
         && absorptionMode_ != "value"
        )
        {
            FatalIOErrorInFunction(dict)
                << "absorptionCelerity " << absorptionMode_ << " unknown: use"
                << " shallow, wave or a value [m/s]" << exit(FatalIOError);
        }
    }

    if (dict.found("value"))
    {
        fvPatchVectorField::operator=
        (
            vectorField("value", dict, p.size())
        );
    }
    else
    {
        fvPatchVectorField::operator=(vector::zero);
    }
}


Foam::nhWaveVelocityFvPatchVectorField::nhWaveVelocityFvPatchVectorField
(
    const nhWaveVelocityFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchVectorField(ptf, p, iF, mapper),
    waveDict_(ptf.waveDict_),
    activeAbsorption_(ptf.activeAbsorption_),
    absorptionMode_(ptf.absorptionMode_),
    absorptionCelerity_(ptf.absorptionCelerity_),
    swlGiven_(ptf.swlGiven_),
    swl_(ptf.swl_),
    etaName_(ptf.etaName_),
    layerAverage_(ptf.layerAverage_),
    localDepth_(ptf.localDepth_),
    fixedDischarge_(ptf.fixedDischarge_),
    dryDepth_(ptf.dryDepth_),
    zbFace_(),
    meanLevelTime_(ptf.meanLevelTime_),
    meanLevel_(ptf.meanLevel_),
    meanLevelIndex_(-1),
    wavePtr_(nullptr),
    gMag_(0)
{}


Foam::nhWaveVelocityFvPatchVectorField::nhWaveVelocityFvPatchVectorField
(
    const nhWaveVelocityFvPatchVectorField& ptf
)
:
    fixedValueFvPatchVectorField(ptf),
    waveDict_(ptf.waveDict_),
    activeAbsorption_(ptf.activeAbsorption_),
    absorptionMode_(ptf.absorptionMode_),
    absorptionCelerity_(ptf.absorptionCelerity_),
    swlGiven_(ptf.swlGiven_),
    swl_(ptf.swl_),
    etaName_(ptf.etaName_),
    layerAverage_(ptf.layerAverage_),
    localDepth_(ptf.localDepth_),
    fixedDischarge_(ptf.fixedDischarge_),
    dryDepth_(ptf.dryDepth_),
    zbFace_(),
    meanLevelTime_(ptf.meanLevelTime_),
    meanLevel_(ptf.meanLevel_),
    meanLevelIndex_(-1),
    wavePtr_(nullptr),
    gMag_(0)
{}


Foam::nhWaveVelocityFvPatchVectorField::nhWaveVelocityFvPatchVectorField
(
    const nhWaveVelocityFvPatchVectorField& ptf,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(ptf, iF),
    waveDict_(ptf.waveDict_),
    activeAbsorption_(ptf.activeAbsorption_),
    absorptionMode_(ptf.absorptionMode_),
    absorptionCelerity_(ptf.absorptionCelerity_),
    swlGiven_(ptf.swlGiven_),
    swl_(ptf.swl_),
    etaName_(ptf.etaName_),
    layerAverage_(ptf.layerAverage_),
    localDepth_(ptf.localDepth_),
    fixedDischarge_(ptf.fixedDischarge_),
    dryDepth_(ptf.dryDepth_),
    zbFace_(),
    meanLevelTime_(ptf.meanLevelTime_),
    meanLevel_(ptf.meanLevel_),
    meanLevelIndex_(-1),
    wavePtr_(nullptr),
    gMag_(0)
{}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

const Foam::regularWave&
Foam::nhWaveVelocityFvPatchVectorField::wave() const
{
    if (!wavePtr_)
    {
        gMag_ = mag(meshObjects::gravity::New(db().time()).value());

        if (!swlGiven_ && db().foundObject<IOdictionary>("NHFOAMProperties"))
        {
            swl_ =
                db().lookupObject<IOdictionary>("NHFOAMProperties")
               .getOrDefault<scalar>("stillWaterLevel", 0);
        }

        Info<< "nhWaveVelocity on patch " << patch().name() << ":" << endl;
        wavePtr_.reset(new regularWave(waveDict_, gMag_, swl_));
    }

    return *wavePtr_;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::nhWaveVelocityFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const regularWave& w = wave();
    const scalar t = db().time().value();

    const vectorField& Cf = patch().Cf();

    vectorField Up(Cf.size());

    if (layerAverage_)
    {
        // Average of the wave's velocity profile over the height of each
        // face (lowest to highest point), at the face centre in plan
        const polyPatch& pp = patch().patch();
        const pointField& pts = pp.localPoints();
        const faceList& fcs = pp.localFaces();

        forAll(Cf, i)
        {
            scalar zLow = GREAT, zHigh = -GREAT;

            for (const label pi : fcs[i])
            {
                zLow = min(zLow, pts[pi].z());
                zHigh = max(zHigh, pts[pi].z());
            }

            Up[i] = w.velocity(Cf[i], t, zLow, zHigh);
        }
    }
    else
    {
        forAll(Cf, i)
        {
            Up[i] = w.velocity(Cf[i], t);
        }
    }

    if (activeAbsorption_ && db().foundObject<volScalarField>(etaName_))
    {
        // Elevation of the boundary columns at the old time level against
        // the target at their centres
        const volScalarField& eta =
            db().lookupObject<volScalarField>(etaName_);
        const scalarField etaC
        (
            eta.boundaryField()[patch().index()].patchInternalField()
        );
        const vectorField Cn(patch().Cn());
        const vectorField n(patch().nf());
        const scalar t0 = t - db().time().deltaTValue();

        const scalar h = w.depth();
        scalar c = Foam::sqrt(gMag_*h);
        if (absorptionMode_ == "wave")
        {
            c = w.phaseSpeed();
        }
        else if (absorptionMode_ == "value")
        {
            c = absorptionCelerity_;
        }

        scalarField etaR(Up.size());
        forAll(Up, i)
        {
            etaR[i] = etaC[i] - swl_ - w.eta(Cn[i], t0);
        }

        scalarField cOverH(Up.size(), c/h);

        if (localDepth_ || fixedDischarge_)
        {
            if (zbFace_.size() != Up.size())
            {
                // Lowest point of the faces of each boundary column (the
                // faces with the same position in plan)
                const polyPatch& pp = patch().patch();
                const pointField& pts = pp.localPoints();
                const faceList& fcs = pp.localFaces();
                std::map<std::pair<long long, long long>, scalar> low;
                scalar len = GREAT;
                forAll(fcs, i)
                {
                    len = min(len, Foam::sqrt(pp.magFaceAreas()[i]));
                }
                const scalar tol = max(1e-3*len, SMALL);
                auto key = [&](const label i)
                {
                    return std::make_pair
                    (
                        static_cast<long long>(std::llround(Cf[i].x()/tol)),
                        static_cast<long long>(std::llround(Cf[i].y()/tol))
                    );
                };
                forAll(fcs, i)
                {
                    scalar z = GREAT;
                    for (const label pi : fcs[i])
                    {
                        z = min(z, pts[pi].z());
                    }
                    auto it = low.find(key(i));
                    if (it == low.end())
                    {
                        low[key(i)] = z;
                    }
                    else
                    {
                        it->second = min(it->second, z);
                    }
                }
                zbFace_.setSize(Up.size());
                forAll(fcs, i)
                {
                    zbFace_[i] = low[key(i)];
                }
            }

            if (fixedDischarge_)
            {
                // The lowest point of the faces is taken once, so a bed
                // that moves at the boundary is not followed
                forAll(Up, i)
                {
                    Up[i] *= h/max(etaC[i] - zbFace_[i], 0.1*h);
                }
            }

            forAll(Up, i)
            {
                if (!localDepth_)
                {
                    break;
                }
                const scalar D = etaC[i] - zbFace_[i];
                if (D <= dryDepth_)
                {
                    Up[i] = Zero;
                    etaR[i] = 0;
                }
                cOverH[i] = Foam::sqrt(gMag_/max(D, max(dryDepth_, SMALL)));
            }
        }

        if (meanLevelTime_ > 0)
        {
            // The mean level of the boundary (the set-up of a current
            // against friction, a tide) is not absorbed: a running mean of
            // the residual over the patch, updated once per time step
            const label ti = db().time().timeIndex();
            if (ti != meanLevelIndex_)
            {
                const scalar area = gSum(patch().magSf());
                const scalar avg =
                    area > VSMALL ? gSum(etaR*patch().magSf())/area : 0;
                const scalar a =
                    db().time().deltaTValue()
                   /(meanLevelTime_ + db().time().deltaTValue());

                meanLevel_ += a*(avg - meanLevel_);
                meanLevelIndex_ = ti;
            }
            etaR -= meanLevel_;
        }

        forAll(Up, i)
        {
            Up[i] += cOverH[i]*etaR[i]*n[i];
        }
    }

    vectorField::operator=(Up);

    fixedValueFvPatchVectorField::updateCoeffs();
}


void Foam::nhWaveVelocityFvPatchVectorField::write(Ostream& os) const
{
    fvPatchVectorField::write(os);
    os.writeEntry("activeAbsorption", activeAbsorption_);
    if (layerAverage_)
    {
        os.writeEntry("layerAverage", layerAverage_);
    }
    if (fixedDischarge_)
    {
        os.writeEntry("fixedDischarge", fixedDischarge_);
    }
    if (localDepth_)
    {
        os.writeEntry("localDepth", localDepth_);
        os.writeEntry("dryDepth", dryDepth_);
    }
    if (meanLevelTime_ > 0)
    {
        os.writeEntry("meanLevelTime", meanLevelTime_);
        os.writeEntry("meanLevel", meanLevel_);
    }
    if (absorptionMode_ == "value")
    {
        os.writeEntry("absorptionCelerity", absorptionCelerity_);
    }
    else
    {
        os.writeEntry("absorptionCelerity", absorptionMode_);
    }
    if (swlGiven_)
    {
        os.writeEntry("stillWaterLevel", swl_);
    }
    os.writeEntryIfDifferent<word>("eta", "eta", etaName_);
    waveDict_.writeEntry("wave", os);
    writeEntry("value", os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchVectorField,
        nhWaveVelocityFvPatchVectorField
    );
}

// ************************************************************************* //
