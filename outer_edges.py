"""
outer_edges.py — Outer-cylinder boundary edges for blockMeshDict.

Same logic hub_edges.py but for the outer wedge boundary.  Three categories:

  Outer ring arcs at z=0, z_mid, z_max:
       Consecutive top_sequence pairs around the outer boundary.
       At z_mid, skip pairs that cross the ogrid face (J to O, R to N).

  Transition arcs at z = z_hub:
       p90(layer 0) to inner vertex (O or R) at z_mid

  3Diagonal arcs on the outer cylinder:
       Inner vertex at z=0/z_max to ogrid p45/p135 at layer 0
"""

import numpy as np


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


def build_outer_edges(params, topo, local_to_global, vertices, ogrid_faces,
                      face_cfg=None):
    """
    Build outer-cylinder arc edges.

    Parameters
    ----------
    params : dict   (needs r_wedge, N, z_levels)
    topo   : dict   (needs top_sequence, vertex_labels)
    local_to_global : dict   (wedge, k, i2d) → global index
    vertices : list of (x,y,z)
    ogrid_faces : list of face dicts from build_ogrid
    face_cfg : dict, optional  (needs right_inner, right_cut, left_inner, left_cut)

    Returns
    -------
    list of formatted edge strings for blockMeshDict
    """
    from meshGenerator_final.ogrid import DEFAULT_OGRID_FACES
    if face_cfg is None:
        face_cfg = DEFAULT_OGRID_FACES

    R   = params["r_wedge"]
    N   = params["N"]
    nz  = len(params["z_levels"])

    # Local 2D indices for the top_sequence (outer boundary vertex order)
    labels = topo["vertex_labels"]
    top_seq = [labels.index(lbl) for lbl in topo["top_sequence"]] #indices for top sequence

    # Identify the radial-edge adjacent pairs to skip at z_mid
    i_right_inner = face_cfg["right_inner"][0]   # O
    i_right_cut   = face_cfg["right_cut"][0]     # J
    i_left_inner  = face_cfg["left_inner"][0]    # R
    i_left_cut    = face_cfg["left_cut"][0]      # N

    skip_at_zmid = {
        (i_right_cut, i_right_inner),   # J→O
        (i_left_inner, i_left_cut),     # R→N
    }

    # Layer-0 ogrid faces for transition and diagonal arcs
    outer_faces = [F for F in ogrid_faces if F["layer"] == 0]

    def arc(g0, g1):
        mid = _cyl_mid(vertices[g0], vertices[g1], R)
        return f"    arc {g0} {g1} {_fmt(mid)}"

    lines = []

    for w in range(N):
        lines.append(f"    // outer arcs — wedge {w}")

        #Outer ring arcs
        for k in range(nz):
            is_mid = (k == nz // 2)
            for j in range(len(top_seq) - 1):
                pair = (top_seq[j], top_seq[j + 1])
                if is_mid and pair in skip_at_zmid:
                    continue
                ga = local_to_global[(w, k, pair[0])]
                gb = local_to_global[(w, k, pair[1])]
                lines.append(arc(ga, gb))

        # Ogrid-related arcs (transition + diagonal)
        Fr = next((F for F in outer_faces
                   if F["wedge"] == w and F["side"] == "right"), None)
        Fl = next((F for F in outer_faces
                   if F["wedge"] == w and F["side"] == "left"), None)

        if Fr:
            # Right: v1=O(z_hi), v2=O(z_mid), v3=O(z_lo)
            lines.append(arc(Fr["v2"], Fr["p90"]))     # O(z_mid) → p90
            lines.append(arc(Fr["v3"], Fr["p45"]))     # O(z_lo)  → p45
            lines.append(arc(Fr["v1"], Fr["p135"]))    # O(z_hi)  → p135

        if Fl:
            # Left: v1=R(z_lo), v2=R(z_mid), v3=R(z_hi)
            lines.append(arc(Fl["v2"], Fl["p90"]))     # R(z_mid) → p90
            lines.append(arc(Fl["v1"], Fl["p135"]))    # R(z_lo)  → p135
            lines.append(arc(Fl["v3"], Fl["p45"]))     # R(z_hi)  → p45

        lines.append("")

    return lines