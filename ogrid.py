"""
SECTION - O-Grid Blade Cutout Blocks

Builds semicircular 4 block O-grid topology on the left and right radial faces
of every wedge. Applied to 4 layers
Layer 0 at r_wedge and hub layer at r_hub use the Steinmetz curve with spline edges.
Intermediate layers use flat semicircles with arc edges.

The cutout radius can vary per layer (tapered cutout) to handle blade
chords that are larger than the hub cylinder constraint allows.
"""

import math
import numpy as np
from collections import defaultdict
from meshGenerator_final.steinmetz import blade_point



# Based on 23 point grid, these are the vertex index groups for left/right inner and cut faces
# 'Cut' faces are radial and 'inner' faces are the next column inside of these 
DEFAULT_OGRID_FACES = {
    "right_inner": [14, 10, 6, 3],   # O, K, G, D
    "right_cut":   [9, 5, 2, 0],     # J, F, C, A
    "left_inner":  [17, 12, 7, 3],   # R, M, H, D
    "left_cut":    [13, 8, 4, 1],    # N, I, E, B
}


# GEOMETRY HELPER FUNCTIONS


def _fmt(p):
    """Format a 3D point for blockMeshDict output."""
    return f"({p[0]:.8f} {p[1]:.8f} {p[2]:.8f})"


def _fix_hex(blk, vertices):
    """Make sure the hex block has positive orientation. If not, flip vertices 1,3 and 5,7."""
    v = np.array([vertices[i] for i in blk])
    if np.dot(np.cross(v[1] - v[0], v[3] - v[0]), v[4] - v[0]) > 0:
        return blk
    b = list(blk)
    b[1], b[3] = b[3], b[1]
    b[5], b[7] = b[7], b[5]
    return tuple(b)


def _get_or_add_vertex(vertices, point, tol):
    """Return the index of a point, reusing any existing vertex within tol distance (searches backward)."""
    pt = np.asarray(point, dtype=float)
    for i in range(len(vertices) - 1, -1, -1):
        if np.linalg.norm(np.asarray(vertices[i]) - pt) < tol:
            return i
    idx = len(vertices)
    vertices.append((float(pt[0]), float(pt[1]), float(pt[2])))
    return idx


def _blade_params(wedge, side, N, theta1):
    """Get the blade axis angle and sign for a given wedge and side (right or left)."""
    if side == "right":
        return wedge * theta1, +1
    else:
        return ((wedge + 1) % N) * theta1, -1


#%%
"""
Per-Layer Cutout Radius
"""

def compute_layer_cutout_radii(vertices, face_cfg, params):
    """
    Work out the semicircle cutout radius for each ogrid layer.

    Uses r_cutout from params, but clips each layer to steinmetz
    geometric maximum for N wedges: r_pos * sin(pi/N).
    
    Alternatively use 'r_cutout_layers' if defined in params
    Otherwise compute from the single 'r_cutout' value.

    Returns a list of radii, one per layer from r_wedge to r_hub.
    """
    if "r_cutout_layers" in params:
        return list(params["r_cutout_layers"])

    N         = params["N"]
    r_desired = params["r_cutout"]
    cut_i2ds  = face_cfg["right_cut"]
    sin_limit = math.sin(math.pi / N) #Steinmetz cut limit

    radii = []
    for i2d in cut_i2ds:
        x, y, z = vertices[i2d]
        r_pos = math.sqrt(x**2 + y**2)
        r_max = r_pos * sin_limit * 0.95   # 5% safety margin
        radii.append(min(r_desired, r_max))

    return radii



"""
Semicircle Geometry
"""

def _build_semicircle(Ptop, Pmid, Pbot, Pbulge, r):
    """
    Build 5 structural points (m1, m2, p45, p90, p135) + 4 arc midpoints (a1-a4) for a flat semicircular cutout.
    The semicircle sits in the plane defined by the blade edge direction (Ptop and Pbot) and bulge direction.
    """
    Ptop, Pmid = np.asarray(Ptop, float), np.asarray(Pmid, float) #convert points to numpy vectors
    Pbot, Pbulge = np.asarray(Pbot, float), np.asarray(Pbulge, float)

    # Create a unit vector along the edge
    edge_dir = Ptop - Pbot
    edge_dir /= np.linalg.norm(edge_dir)

    # Starting from Pmid, move a distance of r along the edge (in each direction)
    M1 = Pmid + r * edge_dir
    M2 = Pmid - r * edge_dir
    xdir = -edge_dir     # Direction along cut edge
    v = Pbulge - Pmid    # P bulge indicates which way to make cut
    vperp = v - np.dot(v, edge_dir) * edge_dir
    ydir = vperp / np.linalg.norm(vperp)    # Perpendicular direction (bulge direction)

    # Draw a circle with centre Pmid, for extracting arc points
    def pt(t):
        return Pmid + r * (np.cos(t) * xdir + np.sin(t) * ydir)

    # m1 and m2 are the anchor points
    #p45 p90 p135 are three equally spaced points on the circle
    #a1-a4 are the arcs to connect from m1 - p45 - p90 - p135 - m2
    return dict(
        m1=M1, m2=M2,
        p45=pt(np.pi / 4), p90=pt(np.pi / 2), p135=pt(3 * np.pi / 4),
        a1=pt(np.pi / 8),  a2=pt(3 * np.pi / 8),
        a3=pt(5 * np.pi / 8), a4=pt(7 * np.pi / 8),
    )


"""
Steinmetz Geometry
"""

def _build_steinmetz_points(alpha, sign, side, R, r_cutout, z_hub, n_spline=2):
    """
    Build the Steinmetz-curve points for a face sitting on a cylinder of radius R.
    Used only for the r_wedge and r_hub cylinder layers (intermediate ones use arcs).
    n_spline defines how many intermediate points to use for splines
    """

    # Given an angle phi, return a 3D pointon Steinmetz curve
    def bp(phi):
        return blade_point(phi, alpha, sign, R, r_cutout, z_hub)

    # Angle sequence for points (reversed for left radial side)
    phi_seq = [0, 45, 90, 135, 180] if side == "right" else [180, 135, 90, 45, 0]

    pts = {k: bp(phi) for k, phi in
           zip(["m1", "p135", "p90", "p45", "m2"], phi_seq)}

    # Build spline segments between each consecutive pair of phi values
    # O grid points now on a steinmetz curve
    segments = []

    # Loop over m1-p135, p135-p90 etc. and create smooth spline curves
    for i in range(4):
        phi_a, phi_b = phi_seq[i], phi_seq[i + 1]
        step = (phi_b - phi_a) / (n_spline + 1)
        segments.append([bp(phi_a + step * (j + 1)) for j in range(n_spline)])

    pts["spline_segments"] = segments
    return pts                            # Returns key points (m1, p45 etc) and splines between them



"""
Face Construction
"""

def _build_faces(N, nz, local_to_global, face_cfg):
    """
    Builds a list of face descriptors (one per wedge/side/layer)
    Each face stores the global vertex indices for its inner and cut boundaries.
    """
    faces = []

    # Loop over wedges
    for w in range(N):
        # Loop over radial sides
        for side, inner_key, cut_key in [
            ("right", "right_inner", "right_cut"),
            ("left",  "left_inner",  "left_cut"),
        ]:

            # Loop over radial layers, inn_i2d = index of inner vertex in 2D, cut_i2d = index of cutout vertex in 2D
            for layer, (inn_i2d, cut_i2d) in enumerate(
                zip(face_cfg[inner_key], face_cfg[cut_key])
            ):

                # Get the same point at all z-levels and convert to 3D indices
                inn_z = [local_to_global[(w, k, inn_i2d)] for k in range(nz)]
                cut_z = [local_to_global[(w, k, cut_i2d)] for k in range(nz)]

                # Define low and bottom, and flip for left side (for correct block ordering)
                lo, hi = 0, -1
                if side == "left":
                    lo, hi = hi, lo

                # Build face dict per wedge/side/layer of v0-v5
                faces.append(dict(
                    wedge=w, side=side, layer=layer,
                    v0=cut_z[hi], v5=cut_z[nz // 2], v4=cut_z[lo],
                    v1=inn_z[hi], v2=inn_z[nz // 2],  v3=inn_z[lo],
                ))
    return faces    # Retruns list of face descriptors

# Each face contains inner surface (v1-v3) and cut surface (v0 and v4)




# Core Geometry Builder

def _add_ogrid_vertices(vertices, faces, params, face_cfg, r_cutout_layers):
    """
    For each face, compute the semicircle or Steinmetz geometry using the per-layer cutout radius.

    Add new vertices to global list
    
    """
    tol      = params["tol"]   #tolerance for merging duplicate vertices
    r_hub    = params["r_hub"]
    R_outer  = params["r_wedge"]
    N        = params["N"]
    theta1   = params["theta1"]
    n_spline = params.get("n_spline_pts", 2) # number of intermediate spline points
    nz       = len(params["z_levels"])
    z_hub    = params["z_levels"][nz // 2] # middle z plane (hub height)
    hub_layer = len(face_cfg["right_inner"]) - 1  # index of hub radial layer


    # Loop over each face and get the cutout on that layer
    for F in faces:
        r = r_cutout_layers[F["layer"]]

        # Determine which cylinder surface this layer sits on (if any)
        if F["layer"] == 0:  #Layer 0 is at r_wedge
            R_surface = R_outer
        elif F["layer"] == hub_layer:
            R_surface = r_hub
        else:
            R_surface = None

        # Cylinder layers get Steinmetz splines 
        if R_surface is not None:
            alpha, sign = _blade_params(F["wedge"], F["side"], N, theta1) # Compute angular orientation for this wedge, side
            geom = _build_steinmetz_points(
                alpha, sign, F["side"], R_surface, r, z_hub, n_spline)
            F["edge_type"] = "spline"                              # Mark edges as splines
            F["spline_points"] = geom["spline_segments"]           # Store spline intermediate points
        
        # Intermediate layers get semicircle arcs
        else:
            geom = _build_semicircle(
                vertices[F["v0"]], vertices[F["v5"]], vertices[F["v4"]], 
                vertices[F["v2"]], r)                       # Build semicircular arc using reference points
            F["edge_type"] = "arc"
            F["arc_midpoints"] = [geom["a1"], geom["a2"], geom["a3"], geom["a4"]]

        # Add the 5 structural points to the global vertex list
        for key in ("m1", "m2", "p45", "p90", "p135"):
            F[key] = _get_or_add_vertex(vertices, geom[key], tol)  # Remove duplicates within a threshold tol


"""
Hex Block Construction
"""

def _face_quads(F):
    """Subdivide each face (two blocks thick) into the 4 quads."""
    return [
        (F["v0"],   F["m1"],   F["p135"], F["v1"]),
        (F["p135"], F["p90"],  F["v2"],   F["v1"]),
        (F["p90"],  F["p45"],  F["v3"],   F["v2"]),
        (F["p45"],  F["m2"],   F["v4"],   F["v3"]),
    ]


def _build_ogrid_blocks(faces, vertices):
    """
    Build hex blocks by pairing quads between adjacent radial layers.

    """
    groups = defaultdict(list)

    # Group faces by wedge and side
    for F in faces:
        groups[(F["wedge"], F["side"])].append(F)

    blocks = []

    # Loop through each wedge, side
    for key in sorted(groups):

        # Sort faces radially outwrad to inward i.e from r_wedge to r_hub layer
        flist = sorted(groups[key], key=lambda f: f["layer"])
        
        # Combine pairs of adjacent layers (Layer 0 + Layer 1, Layer 1 + Layer 2 etc).
        for i in range(len(flist) - 1):

            #Each layer has 4 quads - pair the top layer and bottom layer to form blocks
            for top_layer_quad, bottom_layer_quad in zip(_face_quads(flist[i]), _face_quads(flist[i + 1])):
                blocks.append(_fix_hex((*top_layer_quad, *bottom_layer_quad), vertices)) # Build blocks and check orientation
    return blocks



"""
Block Removal
"""

def _remove_cut_blocks(blocks, faces):
    """Remove original radial blocks that touch any cut-face anchor vertex."""
    cut_verts = set()
    
    # Collect all vertices on cut boundary
    for F in faces:
        cut_verts.update([F["v0"], F["v5"], F["v4"]])

    kept, removed = [], []

    # If any block touches a cut edge - remove it
    for b in blocks:
        (removed if any(v in cut_verts for v in b) else kept).append(b)
    return kept, removed



"""
Edge Formatting
"""

def format_ogrid_edges(faces, vertices):
    """Format edge strings (arcs or splines) for blockMeshDict."""
    lines = []
    for F in faces:
        lines.append(f"    // wedge {F['wedge']} {F['side']} layer {F['layer']}")

        if F.get("edge_type") == "spline":
            pairs = [("m1", "p135"), ("p135", "p90"), ("p90", "p45"), ("p45", "m2")]
            for (ka, kb), seg_pts in zip(pairs, F["spline_points"]):
                lines.append(f"    spline {F[ka]} {F[kb]}")
                lines.append( "    (")
                for pt in seg_pts:
                    lines.append(f"        {_fmt(pt)}")
                lines.append( "    )")
        else:
            a1, a2, a3, a4 = F["arc_midpoints"]
            lines.append(f"    arc {F['m1']}   {F['p135']} {_fmt(a4)}")
            lines.append(f"    arc {F['p135']} {F['p90']}  {_fmt(a3)}")
            lines.append(f"    arc {F['p90']}  {F['p45']}  {_fmt(a2)}")
            lines.append(f"    arc {F['p45']}  {F['m2']}   {_fmt(a1)}")

        lines.append("")
    return lines



"""
Full Build Section
"""

def build_ogrid(global_vertices, blocks, params, local_to_global, face_cfg=None):
    """
    Build O-grid cutout blocks for all wedges.

    The cutout radius varies per layer. If params['r_cutout_layers'] is  set,
    those values are used directly. Otherwise the single ['r_cutout'] value is
    used, clipped per layer to the Steinmetz limit (r_pos * sin(pi/N)).

    Returns (vertices, final_blocks, faces, r_cutout_layers).
    The r_cutout_layers list is needed by blade_mesh to match the taper.
    """
    if face_cfg is None:
        face_cfg = DEFAULT_OGRID_FACES

    N, nz = params["N"], len(params["z_levels"])

    # For the 4 quad set up to work, there must be 3 z-levels, ie two blocks
    assert nz == 3, f"O-grid requires 3 z-levels, got {nz}."

    # COpy vertices
    vertices = [tuple(v) for v in global_vertices]
    n_orig = len(vertices)

    # Work out the cutout radius for each layer
    r_cutout_layers = compute_layer_cutout_radii(global_vertices, face_cfg, params)

    # Build faces, add new vertices to global, build ogrid blocks, remove the original cut blocks
    faces = _build_faces(N, nz, local_to_global, face_cfg)
    _add_ogrid_vertices(vertices, faces, params, face_cfg, r_cutout_layers)
    ogrid_blocks = _build_ogrid_blocks(faces, vertices)
    kept, removed = _remove_cut_blocks(blocks, faces)

    # Optional print outs for debugging
    n_new = len(vertices) - n_orig
    print(f"O-grid: {n_orig} orig + {n_new} new verts "
          f"({len(faces) * 5 - n_new} merged) | "
          f"{len(kept)} kept + {len(ogrid_blocks)} ogrid = "
          f"{len(kept) + len(ogrid_blocks)} blocks")
    print(f"  r_cutout per layer: {['%.2f' % r for r in r_cutout_layers]}")

    return vertices, kept, ogrid_blocks, faces, r_cutout_layers