import math

def rotate_z(point, theta):
    """
    Rotate (x,y,z) about the z-axis by angle theta (radians).
    """
    x, y, z = point
    c = math.cos(theta)
    s = math.sin(theta)

    xr = c * x - s * y # clockwise rotation formula for x point
    yr = s * x + c * y # clockwise rotation formula for y point

    return (xr, yr, z)


def replicate_wedges(vertices_wedge, params, topo):
    """
    Replicate a single wedge around the axis.

    Returns:
      global_vertices : list of rotated vertices
      local_to_global : dict mapping (wedge, local_index) -> global_index
    """

    N = params["N"]
    theta1 = params["theta1"]
    n2d = topo["n_vertices"]
    nz = len(params["z_levels"])

    global_vertices = []
    local_to_global = {}

    for w in range(N):
        theta = w * theta1
        for k in range(nz):
            for i2d in range(n2d):
                idx = k * n2d + i2d
                g = len(global_vertices)
                global_vertices.append(rotate_z(vertices_wedge[idx], theta))
                local_to_global[(w, k, i2d)] = g

    return global_vertices, local_to_global
