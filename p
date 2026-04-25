FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      p;
}

dimensions      [0 2 -2 0 0 0 0];

internalField   uniform 0;

boundaryField
{
    inlet
    {
        type            zeroGradient;
    }
    outlet
    {
        type            fixedValue;
        value           uniform 0;
    }

hubCapFront
{
    type            zeroGradient;
}

hubCapRear
{
    type            zeroGradient;
}

    outerWalls              { type zeroGradient; }
    upstreamWalls           { type zeroGradient; }
    downstreamWalls         { type zeroGradient; }
    turbineHubWall          { type zeroGradient; }
    blade_0                 { type zeroGradient; }
    blade_1                 { type zeroGradient; }
    blade_2                 { type zeroGradient; }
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

    sectorLeft_0  { type cyclic; }
    sectorLeft_1  { type cyclic; }
    sectorLeft_2  { type cyclic; }
    sectorRight_0 { type cyclic; }
    sectorRight_1 { type cyclic; }
    sectorRight_2 { type cyclic; }
}

// ************************************************************************* //
