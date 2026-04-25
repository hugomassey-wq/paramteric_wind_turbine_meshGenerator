FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      k;
}
dimensions      [0 2 -2 0 0 0 0];
internalField   uniform 0.034;
boundaryField
{
    inlet
    {
        type            fixedValue;
        value           uniform 0.034;
    }
    outlet
    {
        type            zeroGradient;
    }
    turbineHubWall
    {
        type            kqRWallFunction;
        value           uniform 0.034;
    }

    hubCapFront
    {
        type            kqRWallFunction;
        value           uniform 0.034;
    }
    hubCapRear
    {
        type            kqRWallFunction;
        value           uniform 0.034;
    }
    blade_0
    {
        type            kqRWallFunction;
        value           uniform 0.034;
    }
    blade_1
    {
        type            kqRWallFunction;
        value           uniform 0.034;
    }
    blade_2
    {
        type            kqRWallFunction;
        value           uniform 0.034;
    }

    outerWalls              { type zeroGradient; }
    upstreamWalls           { type zeroGradient; }
    downstreamWalls         { type zeroGradient; }

    rotatingAMI             { type cyclicAMI; }
    fixedAMI                { type cyclicAMI; }
    cylinders               { type cyclicAMI; }
    bladeOuterCylinder      { type cyclicAMI; }
    turbineInlet            { type cyclicAMI; }
    interfaceUpInner        { type cyclicAMI; }
    interfaceTurbInOuter    { type cyclicAMI; }
    interfaceUpOuter        { type cyclicAMI; }
    turbineOutlet           { type cyclicAMI; }
    interfaceDownInner      { type cyclicAMI; }
    interfaceTurbOutOuter   { type cyclicAMI; }
    interfaceDownOuter      { type cyclicAMI; }

    // Cyclic sector patches
    sectorLeft_0  { type cyclic; }
    sectorLeft_1  { type cyclic; }
    sectorLeft_2  { type cyclic; }
    sectorRight_0 { type cyclic; }
    sectorRight_1 { type cyclic; }
    sectorRight_2 { type cyclic; }
}
// ************************************************************************* //
