import math

def make_mesh_params(
    N=3,
    z_levels=(0.0, 6.0, 12.0),
    r_hub=1.5,
    r_cutout=1.0,
    r_wedge=60.0,
    tol=1e-9, # geometric tolerance to avoid floating point errors when merging identical vertices
    z_tol=1e-6,  # topology tolerance to avoid floating point errors to identify points on z=0 vs z=1
    n_spline_pts=2,
):
    """
    Define key mesh parameters.

    """

    params = {}

    # user inputs
    params["r_cutout"] = r_cutout
    params["r_hub"] = r_hub     
    params["n_spline_pts"] = n_spline_pts
    params["N"] = N
    params["z_levels"] = list(z_levels)
    params["r_wedge"] = r_wedge
    params["tol"] = tol
    params["z_tol"] = z_tol

    # derived quantities based on user inputs
    params["theta0"] = 0.0
    params["theta1"] = 2.0 * math.pi / N
    params["theta_mid"] = 0.5 * (params["theta0"] + params["theta1"])

    return params
