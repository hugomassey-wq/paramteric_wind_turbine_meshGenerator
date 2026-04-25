FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      nut;
}
dimensions      [0 2 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    inlet
    {
        type            calculated;
        value           uniform 0;
    }
    outlet
    {
        type            calculated;
        value           uniform 0;
    }

    turbineHubWall
    {
        type            nutkWallFunction;
        value           uniform 0;
    }
    hubCapFront
    {
        type            nutkWallFunction;
        value           uniform 0;
    }
    hubCapRear
    {
        type            nutkWallFunction;
        value           uniform 0;
    }
    blade_0
    {
        type            nutkWallFunction;
        value           uniform 0;
    }
    blade_1
    {
        type            nutkWallFunction;
        value           uniform 0;
    }
    blade_2
    {
        type            nutkWallFunction;
        value           uniform 0;
    }

    outerWalls              { type calculated; value uniform 0; }
    upstreamWalls           { type calculated; value uniform 0; }
    downstreamWalls         { type calculated; value uniform 0; }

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
