# Parametric Structured Mesh Generator for Horizontal Axis Wind Turbines

A Python-based parametric blockMesh generator for full-domain CFD simulation 
of a horizontal axis wind turbine (HAWT) in OpenFOAM. Produces a single 
`blockMeshDict` file combining three independently constructed mesh regions.

Developed by Hugo Massey as part of a Master's thesis project at University College Dublin

Mesh architecture

The generator follows three parallel construction streams (wedge mesh, blade mesh, domain mesh) that converge at 
a single blockMeshDict writer which outputs the fully formatted file.

Six AMI (Arbitrary Mesh Interface) pairs handle zone coupling from the upstream region, to the central (rotating) turbine zone, to the downstream region:
- 1 between the rotating wedge zone and the fixed outer domain (used for rotation)
- 4 connecting upstream/downstream extensions to the turbine region
- 1 between the blade mesh and the wedge O-grid cutout


Usage Instructions

1. Install dependencies: `pip install numpy`
2. Place all `.py` files in a folder named `meshGenerator_final`
3. Open `meshGenerator_final.ipynb` in Jupyter one level above that folder
4. Adjust parameters in the `make_mesh_params(...)` cell as needed
5. Run all cells — writes `blockMeshDict` to your specified OpenFOAM case directory
6. In your case directory run `blockMesh`

Contact: hugo.massey@ucdconnect.ie // hugomassey10@gmail.com

## OpenFOAM case files

A sample OpenFOAM case is included with boundary conditions, solver settings, 
and mesh motion configuration for a pimpleFoam simulation with URANS and k-ω SST 
turbulence modelling at U=3 m/s inlet, ω=0.2 rad/s rotor speed (defined in the dynamicMeshDict). The blockMeshDict file generated is also attached.
