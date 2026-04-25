# Parametric Structured Mesh Generator for Horizontal Axis Wind Turbines

A Python-based parametric block mesh generator for full-domain CFD simulation 
of a horizontal axis wind turbine (HAWT) in OpenFOAM. Produces a single 
`blockMeshDict` file combining three independently constructed mesh regions.

Developed for the NREL 5MW reference turbine using OpenFOAM v2412 (ESI).

## Mesh architecture

The generator follows three parallel construction streams that converge at 
the blockMeshDict writer:

- **Wedge mesh** — rotating zone with N=3 wedge sectors, O-grid blade cutouts, 
  and hub topology. TFI-mapped vertices replicated rotationally.
- **Blade mesh** — Kármán-Trefftz conformal mapping generates airfoil profiles 
  at each spanwise station. Chord and twist follow the NREL 5MW distribution.
- **Domain mesh** — fixed outer domain with butterfly hub fill, upstream and 
  downstream extensions, and an outer square boundary.

Six AMI (Arbitrary Mesh Interface) pairs handle zone coupling:
- 1 between the rotating wedge zone and the fixed outer domain
- 4 connecting upstream/downstream extensions to the turbine region
- 1 between the blade mesh and the wedge O-grid cutout

## Files

| File | Purpose |
|------|---------|
| `parameters.py` | All mesh parameters — start here |
| `topology.py` | Wedge block topology |
| `tfi.py` | Transfinite interpolation mapping |
| `ogrid.py` | O-grid blade cutout construction |
| `blade_mesh_generator.py` | Kármán-Trefftz blade profiles |
| `domain.py` | Fixed outer domain blocks |
| `blockmeshdict_writer.py` | Assembles and writes blockMeshDict |
| `meshGenerator_final.ipynb` | Reference notebook — runs full generation |

## Usage

1. Install dependencies: `pip install numpy`
2. Open `meshGenerator_final.ipynb` in Jupyter
3. Adjust parameters in the `make_mesh_params(...)` cell as needed
4. Run all cells — writes `blockMeshDict` to your specified OpenFOAM case directory
5. In your case directory run `blockMesh`, then `checkMesh` to verify

The notebook documents the full parameter set used for the reference case.

## OpenFOAM case files

A sample OpenFOAM case is included with boundary conditions, solver settings, 
and mesh motion configuration for a pimpleFoam simulation with k-ω SST 
turbulence modelling at U=8 m/s inlet, ω=0.89 rad/s rotor speed.
