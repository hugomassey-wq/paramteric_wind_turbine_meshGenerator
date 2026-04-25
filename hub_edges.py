"""
hub_edges.py — Hub-surface arc edges for blockMeshDict.

Generates three categories of arcs, all on the hub cylinder (r = r_hub):

  1. Hub circle arcs at flat z-levels (z=0, z_max):
       From A to D to B around the hub at each end face

  2. Hub circle arcs at z = z_hub:
       p90_right - D - p90_left connecting Steinmetz equator points

  3. Diagonal hub-surface arcs:
       D(z=0)    → low-z Steinmetz points  (ogrid p45_right, p135_left)
       D(z=zmax) → high-z Steinmetz points (ogrid p135_right, p45_left)
"""

import numpy as np


# Format for blockMeshDit
def _fmt(p):
    return f"({p[0]:.8f} {p[1]:.8f} {p[2]:.8f})"


def _cyl_mid(va, vb, R):
    """Arc midpoint on cylinder of radius R."""
    va, vb = np.asarray(va), np.asarray(vb)
    ta, tb = np.arctan2(va[1], va[0]), np.arctan2(vb[1], vb[0])
    d = tb - ta
    if d >  np.pi: d -= 2 * np.pi
    if d < -np.pi: d += 2 * np.pi
    tm = ta + d / 2
    return np.array([R * np.cos(tm), R * np.sin(tm), 0.5 * (va[2] + vb[2])])


def build_hub_edges(params, local_to_global, vertices, ogrid_faces):
    """
    Build hub-surface arc edges.

    Parameters
    ----------
    params : dict   (needs r_hub, N, z_levels)
    local_to_global : dict   (wedge, k, i2d) → global index
    vertices : list of (x,y,z)
    ogrid_faces : list of face dicts from build_ogrid

    Returns
    -------
    list of formatted edge strings for blockMeshDict
    """
    R     = params["r_hub"]
    N     = params["N"]
    nz    = len(params["z_levels"])
    i_A, i_D, i_B = 0, 3, 1   # local 2D indices

    hub_layer = max(F["layer"] for F in ogrid_faces)
    hub_faces = [F for F in ogrid_faces if F["layer"] == hub_layer]

    def arc(g0, g1):
        mid = _cyl_mid(vertices[g0], vertices[g1], R)
        return f"    arc {g0} {g1} {_fmt(mid)}"

    lines = []

    for w in range(N):
        lines.append(f"    // hub arcs — wedge {w}")

        #Hub circle arcs at z=0 and z=z_max
        for k in [0, nz - 1]:
            gA = local_to_global[(w, k, i_A)]
            gD = local_to_global[(w, k, i_D)]
            gB = local_to_global[(w, k, i_B)]
            lines.append(arc(gA, gD))
            lines.append(arc(gD, gB))

        #Hub circle arcs at z_hub (connect p90 points)
        k_mid  = nz // 2
        gD_mid = local_to_global[(w, k_mid, i_D)]

        Fr = next(F for F in hub_faces if F["wedge"] == w and F["side"] == "right")
        Fl = next(F for F in hub_faces if F["wedge"] == w and F["side"] == "left")

        lines.append(arc(Fr["p90"], gD_mid))
        lines.append(arc(gD_mid, Fl["p90"]))

        # Diagonal arcs (D at z=0/z_max to nearby Steinmetz points)
        gD_z0   = local_to_global[(w, 0,      i_D)]
        gD_zmax = local_to_global[(w, nz - 1, i_D)]

        # Right: p45 is near low z, p135 is near high z
        lines.append(arc(gD_z0,   Fr["p45"]))     
        lines.append(arc(gD_zmax, Fr["p135"]))     

        # Left:  p135 is near low z, p45 is near high z
        lines.append(arc(gD_z0,   Fl["p135"]))    
        lines.append(arc(gD_zmax, Fl["p45"]))     

        lines.append("")

    return lines