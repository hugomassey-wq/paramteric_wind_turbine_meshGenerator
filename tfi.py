import numpy as np
import math

# define 4 space curves which meet at 4 corners (i.e. a wedge shape)

def boundary_top(u, params):
    """Outer arc at distance r_wedge."""
    theta = params["theta0"] + u * (params["theta1"] - params["theta0"])
    r = params["r_wedge"]
    return np.array([r * np.cos(theta), r * np.sin(theta)])

def boundary_bottom(u, params):
    """Inner arc at distance r_hub."""
    theta = params["theta0"] + u * (params["theta1"] - params["theta0"])
    r = params["r_hub"]
    return np.array([r * np.cos(theta), r * np.sin(theta)])

def boundary_left(v, params):
    """Radial line at theta0."""
    p0 = boundary_bottom(0.0, params)
    p1 = boundary_top(0.0, params)
    return (1.0 - v) * p0 + v * p1

def boundary_right(v, params):
    """Radial line at theta1."""
    p0 = boundary_bottom(1.0, params)
    p1 = boundary_top(1.0, params)
    return (1.0 - v) * p0 + v * p1

def tfi_map(u, v, params):
    """
    2D Transfinite Interpolation mapping from logical (u,v) -> physical (x,y)

    Terms:
    - linear blend of left and right boundaries (depends on u)
    - linear blend of bottom/top boundaries (depends on v)
    - subtract the bilinear corner blend (to avoid counting corners twice)
    """

    # Side boundaries at this v
    C0 = boundary_left(v, params)   # u = 0 side
    C1 = boundary_right(v, params)  # u = 1 side

    # Top/bottom boundaries at this u
    D0 = boundary_bottom(u, params) # v = 0 side
    D1 = boundary_top(u, params)    # v = 1 side

    # Corner points (fixed)
    X00 = boundary_bottom(0.0, params)  # (u=0,v=0)
    X10 = boundary_bottom(1.0, params)  # (u=1,v=0)
    X01 = boundary_top(0.0, params)     # (u=0,v=1)
    X11 = boundary_top(1.0, params)     # (u=1,v=1)

    # TFI formula
    P = ((1.0 - u) * C0 + u * C1 +
         (1.0 - v) * D0 + v * D1 -
         ((1.0 - u) * (1.0 - v) * X00 +
          u * (1.0 - v) * X10 +
          (1.0 - u) * v * X01 +
          u * v * X11))

    return P  # numpy array [x, y]

def build_wedge_vertices_layers(topo, params, u_map, v_map):
    """
    Build the 3D vertices for a single wedge by applying TFI in (x,y)
    and extruding at z_levels.
    """
    verts = []
    
    for z in params["z_levels"]:
        for lbl in topo["vertex_labels"]:
            u = u_map[lbl]
            v = v_map[lbl]
            xy = tfi_map(u, v, params)
            verts.append((float(xy[0]), float(xy[1]), float(z)))

    return verts
    
def project_hub_vertices(vertices, topo, params):
    """Project D-vertices onto the hub cylinder (r_hub) after TFI.
    A and B are at v=0, already on the inner arc at r_hub (don't need projection).
      """
    r_hub = params["r_hub"]
    i_D = topo["vertex_labels"].index("D")
    n2d = topo["n_vertices"]
    nz = len(params["z_levels"])
    for k in range(nz):
        idx = k * n2d + i_D
        x, y, z = vertices[idx]
        r = math.sqrt(x**2 + y**2)
        if r > 1e-12:
            s = r_hub / r
            vertices[idx] = (float(x * s), float(y * s), float(z))