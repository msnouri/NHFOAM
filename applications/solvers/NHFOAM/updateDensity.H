// Relative density difference of the stratifying scalars (createFields.H)
if (stratified)
{
    scalarField& rp = rhoPrime.primitiveFieldRef();
    rp = 0;

    forAll(stratFields, i)
    {
        const scalarField ds(stratFields[i].primitiveField() - stratRef[i]);
        rp += stratBeta[i]*ds;
        if (stratBeta2[i] != 0)
        {
            rp += stratBeta2[i]*sqr(ds);
        }
    }

    rhoPrime.correctBoundaryConditions();
}
