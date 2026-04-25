"""
domain.py — Outer domain mesh + boundary definitions for the wind turbine blockMesh.

    Three axial zones (upstream / fixed annulus / downstream) plus
    12-block butterfly hub fills at each end. AMI patches connect to
    the rotating wedge via the fixedAMI / interfaceUp* / interfaceDown* pairs.

    grading convention: value = last_cell / first_cell
      > 1  grow outward/downstream (coarsen away from rotor)
      < 1  shrink toward interface (refine at rotor face)
"""

import numpy as np
import math



#  GEOMETRY HELPERS


def _circle_pts(n, r):
    """n equally spaced points on circle of radius r."""
    angles = np.linspace(0, 2*np.pi, n, endpoint=False)
    return np.column_stack([r*np.cos(angles), r*np.sin(angles)])

def _circle_mids(n, r):
    """n arc midpoints on circle of radius r (offset by half-sector)."""
    angles = np.linspace(0, 2*np.pi, n, endpoint=False) + np.pi/n
    return np.column_stack([r*np.cos(angles), r*np.sin(angles)])

def _square_pts(n, h):
    """First n points on a square with half-side h, starting from (h,0) and moving CCW."""
    return np.array([
        [h,0],[h,h],[0,h],[-h,h],[-h,0],[-h,-h],[0,-h],[h,-h]
    ], dtype=float)[:n]

def _double_sided_grading(ratio):
    """
    OpenFOAM multi-grading for refinement at both ends of a block edge.

    Splits the block into two equal halves:
      first half  — expansion ratio  (dense at start)
      second half — 1/ratio          (dense at end)

    Returns a string suitable as a simpleGrading component, e.g.:
      ( (0.5 0.5 4) (0.5 0.5 0.25) )
    """
    inv = round(1.0 / ratio, 8)
    return f"( (0.5 0.5 {ratio}) (0.5 0.5 {inv}) )"



#  DOMAIN BUILDER


def build_domain(params, box_half=120.0, z_upstream=-360.0, z_downstream=1208.0,
                 n_ring=8,
                 cells_radial=10, cells_circ=10, cells_rotor=10,
                 cells_upstream=30, cells_downstream=100,
                 cells_hub_fill=3,
                 grading_radial_fixed=5.0,
                 grading_radial_hub=1.0,
                 hub_grading_double_sided=False,
                 grading_upstream_z=0.1,
                 grading_downstream=4.0):
    """
    Build all outer domain blocks with per-block cell counts and grading.

    Outer domain blocks: fixed annular zone, upstream, downstream, hub butterfly fill blcoks.
    """
    R  = params["r_wedge"]
    Rh = params["r_hub"]
    z_levels = params["z_levels"]
    z0, z_max = z_levels[0], z_levels[-1]
    nz = len(z_levels)
    n  = n_ring

    inner_xy  = _circle_pts(n, R)
    inner_mid = _circle_mids(n, R)
    outer_xy  = _square_pts(n, box_half)
    hub_xy    = _circle_pts(n, Rh)
    hub_mid   = _circle_mids(n, Rh)

    # Hub annulus radial grading — single value or double-sided
    _hub_gx = (
        _double_sided_grading(grading_radial_hub)
        if hub_grading_double_sided
        else grading_radial_hub
    )

    # Hub fill geometry using 12 squares
    h_sq = 0.5 * Rh
    sq_xy = np.array([
        [-h_sq, -h_sq], [0.,    -h_sq], [h_sq,  -h_sq],
        [-h_sq,  0.   ], [0.,    0.   ], [h_sq,   0.   ],
        [-h_sq,  h_sq], [0.,     h_sq], [h_sq,   h_sq],
    ], dtype=float)

    # Angular mapping: hub circle point i (at i*45°) to square perimeter point sq_perm[i]
    sq_perm = [5, 8, 7, 6, 3, 0, 1, 2]

    # 2×2 central block quad indices (v0,v1,v2,v3 in each z-slab)
    _CTR = [(0,1,4,3), (1,2,5,4), (3,4,7,6), (4,5,8,7)]

    verts  = []
    blocks = []
    edges  = []
    bnd    = {}

    def add_ring(xy, z):
        """Append ring of n vertices at height z; return starting index."""
        s = len(verts)
        for x, y in xy:
            verts.append((float(x), float(y), float(z)))
        return s

    def add_sq(z):
        """Append 9 square grid vertices at height z; return starting index."""
        s = len(verts)
        for x, y in sq_xy:
            verts.append((float(x), float(y), float(z)))
        return s

    def add_arcs(base, xy_mid, z):
        """Append arc edge strings for a circular ring."""
        for i in range(n):
            j = (i+1) % n
            m = xy_mid[i]
            edges.append(f"    arc {base+i} {base+j} "
                         f"({float(m[0]):.8f} {float(m[1]):.8f} {z:.8f})")


    #  FIXED ZONE: inner circle to outer square, z=0 to z=z_max

    fx_in  = []
    fx_out = []
    for z in z_levels:
        fx_in.append(add_ring(inner_xy, z))
        fx_out.append(add_ring(outer_xy, z))

    for k in range(nz-1):
        for i in range(n):
            j = (i+1) % n
            blk = (fx_in[k]+i,   fx_out[k]+i,  fx_out[k]+j,  fx_in[k]+j,
                   fx_in[k+1]+i, fx_out[k+1]+i, fx_out[k+1]+j, fx_in[k+1]+j)
            blocks.append(("fixedZone", blk,
                           (cells_radial, cells_circ, cells_rotor),
                           (grading_radial_fixed, 1, 1)))

    for k in range(nz):
        add_arcs(fx_in[k], inner_mid, z_levels[k])

    # AMI patch on inner circle (pairs with rotatingAMI on wedge outer cylinder)
    bnd["fixedAMI"] = []
    for k in range(nz-1):
        for i in range(n):
            j = (i+1) % n
            bnd["fixedAMI"].append((fx_in[k]+i, fx_in[k]+j, fx_in[k+1]+j, fx_in[k+1]+i))

    bnd["outerWalls"] = []
    for k in range(nz-1):
        for i in range(n):
            j = (i+1) % n
            bnd["outerWalls"].append((fx_out[k]+i, fx_out[k+1]+i, fx_out[k+1]+j, fx_out[k]+j))

    # End-face AMI patches connecting fixed zone to upstream/downstream
    bnd["interfaceTurbInOuter"] = []
    for i in range(n):
        j = (i+1) % n
        bnd["interfaceTurbInOuter"].append((fx_in[0]+i, fx_in[0]+j, fx_out[0]+j, fx_out[0]+i))

    bnd["interfaceTurbOutOuter"] = []
    for i in range(n):
        j = (i+1) % n
        bnd["interfaceTurbOutOuter"].append((fx_in[-1]+i, fx_out[-1]+i, fx_out[-1]+j, fx_in[-1]+j))

    #  UPSTREAM ZONE: z_upstream to z=0

    # four vertex rings spanning the upstream z-r extent
    up_in_z0   = add_ring(inner_xy, z0) # inner circle at turbine face
    up_out_z0  = add_ring(outer_xy, z0)  # outer square at turbine face
    up_in_far  = add_ring(inner_xy, z_upstream) # inner circle at inlet
    up_out_far = add_ring(outer_xy, z_upstream) # outer square at inlet

    # curved edges on inner rings only — outer square edges are straight
    add_arcs(up_in_z0,  inner_mid, z0)
    add_arcs(up_in_far, inner_mid, z_upstream)

    for i in range(n):
        j = (i+1) % n
        blk = (up_in_far+i,  up_out_far+i, up_out_far+j, up_in_far+j,
               up_in_z0+i,   up_out_z0+i,  up_out_z0+j,  up_in_z0+j)
        blocks.append(("upstreamZone", blk,
                       (cells_radial, cells_circ, cells_upstream),
                       (grading_radial_fixed, 1, grading_upstream_z)))

    bnd["inlet"] = []
    for i in range(n):
        j = (i+1) % n
        bnd["inlet"].append((up_in_far+i, up_in_far+j, up_out_far+j, up_out_far+i))

    bnd["upstreamWalls"] = []
    for i in range(n):
        j = (i+1) % n
        bnd["upstreamWalls"].append((up_out_far+i, up_out_z0+i, up_out_z0+j, up_out_far+j))

    bnd["interfaceUpOuter"] = []
    for i in range(n):
        j = (i+1) % n
        bnd["interfaceUpOuter"].append((up_in_z0+i, up_out_z0+i, up_out_z0+j, up_in_z0+j))

    bnd["interfaceUpInner"] = []


    #  UPSTREAM HUB ANNULUS: hub circle (r=r_hub) to outer wedge boundary (r=r_wedge)

    hub_up_z0  = add_ring(hub_xy, z0)
    hub_up_far = add_ring(hub_xy, z_upstream)

    add_arcs(hub_up_z0,  hub_mid, z0)
    add_arcs(hub_up_far, hub_mid, z_upstream)

    for i in range(n):
        j = (i+1) % n
        blk = (hub_up_far+i, up_in_far+i,  up_in_far+j,  hub_up_far+j,
               hub_up_z0+i,  up_in_z0+i,   up_in_z0+j,   hub_up_z0+j)
        blocks.append(("upstreamZone", blk,
                       (cells_radial, cells_circ, cells_upstream),
                       (_hub_gx, 1, grading_upstream_z)))

    for i in range(n):
        j = (i+1) % n
        bnd["inlet"].append((hub_up_far+i, hub_up_far+j, up_in_far+j, up_in_far+i))

    for i in range(n):
        j = (i+1) % n
        bnd["interfaceUpInner"].append((hub_up_z0+i, up_in_z0+i, up_in_z0+j, hub_up_z0+j))

    #  UPSTREAM HUB FILL: 12-block butterfly mesh

    sq_up_z0  = add_sq(z0)
    sq_up_far = add_sq(z_upstream)

    for a, b, c, d in _CTR:
        blk = (sq_up_far+a, sq_up_far+b, sq_up_far+c, sq_up_far+d,
               sq_up_z0+a,  sq_up_z0+b,  sq_up_z0+c,  sq_up_z0+d)
        blocks.append(("upstreamZone", blk,
                       (cells_circ, cells_circ, cells_upstream),
                       (1, 1, grading_upstream_z)))

    for i in range(n):
        j  = (i+1) % n
        si = sq_perm[i]
        sj = sq_perm[j]
        blk = (sq_up_far+si, hub_up_far+i, hub_up_far+j, sq_up_far+sj,
               sq_up_z0+si,  hub_up_z0+i,  hub_up_z0+j,  sq_up_z0+sj)
        blocks.append(("upstreamZone", blk,
                       (cells_hub_fill, cells_circ, cells_upstream),
                       (1, 1, grading_upstream_z)))

    # hubCapFront: z=z0 faces, outward normal = +z (into turbine)
    bnd["hubCapFront"] = []
    for a, b, c, d in _CTR:
        bnd["hubCapFront"].append((sq_up_z0+a, sq_up_z0+b, sq_up_z0+c, sq_up_z0+d))
    for i in range(n):
        j  = (i+1) % n
        si, sj = sq_perm[i], sq_perm[j]
        bnd["hubCapFront"].append((sq_up_z0+si, hub_up_z0+i, hub_up_z0+j, sq_up_z0+sj))

    # Inlet z=z_upstream: reversed winding (outward normal = −z, away from domain)
    for a, b, c, d in _CTR:
        bnd["inlet"].append((sq_up_far+a, sq_up_far+d, sq_up_far+c, sq_up_far+b))
    for i in range(n):
        j  = (i+1) % n
        si, sj = sq_perm[i], sq_perm[j]
        bnd["inlet"].append((sq_up_far+sj, hub_up_far+j, hub_up_far+i, sq_up_far+si))


    #  DOWNSTREAM ZONE: z=z_max to z_downstream

    dn_in_zmax  = add_ring(inner_xy, z_max)
    dn_out_zmax = add_ring(outer_xy, z_max)
    dn_in_far   = add_ring(inner_xy, z_downstream)
    dn_out_far  = add_ring(outer_xy, z_downstream)

    add_arcs(dn_in_zmax, inner_mid, z_max)
    add_arcs(dn_in_far,  inner_mid, z_downstream)

    for i in range(n):
        j = (i+1) % n
        blk = (dn_in_zmax+i,  dn_out_zmax+i, dn_out_zmax+j, dn_in_zmax+j,
               dn_in_far+i,   dn_out_far+i,  dn_out_far+j,  dn_in_far+j)
        blocks.append(("downstreamZone", blk,
                       (cells_radial, cells_circ, cells_downstream),
                       (grading_radial_hub, 1, grading_downstream)))

    bnd["outlet"] = []
    for i in range(n):
        j = (i+1) % n
        bnd["outlet"].append((dn_in_far+i, dn_out_far+i, dn_out_far+j, dn_in_far+j))

    bnd["downstreamWalls"] = []
    for i in range(n):
        j = (i+1) % n
        bnd["downstreamWalls"].append((dn_out_zmax+i, dn_out_far+i, dn_out_far+j, dn_out_zmax+j))

    bnd["interfaceDownOuter"] = []
    for i in range(n):
        j = (i+1) % n
        bnd["interfaceDownOuter"].append((dn_in_zmax+i, dn_in_zmax+j, dn_out_zmax+j, dn_out_zmax+i))

    bnd["interfaceDownInner"] = []


    #  DOWNSTREAM HUB ANNULUS: hub circle (r=r_hub) to outer wedge boundary (r=r_wedge)

    hub_dn_zmax = add_ring(hub_xy, z_max)
    hub_dn_far  = add_ring(hub_xy, z_downstream)

    add_arcs(hub_dn_zmax, hub_mid, z_max)
    add_arcs(hub_dn_far,  hub_mid, z_downstream)

    for i in range(n):
        j = (i+1) % n
        blk = (hub_dn_zmax+i, dn_in_zmax+i, dn_in_zmax+j, hub_dn_zmax+j,
               hub_dn_far+i,  dn_in_far+i,  dn_in_far+j,  hub_dn_far+j)
        blocks.append(("downstreamZone", blk,
                       (cells_radial, cells_circ, cells_downstream),
                       (_hub_gx, 1, grading_downstream)))

    for i in range(n):
        j = (i+1) % n
        bnd["outlet"].append((hub_dn_far+i, dn_in_far+i, dn_in_far+j, hub_dn_far+j))

    for i in range(n):
        j = (i+1) % n
        bnd["interfaceDownInner"].append((hub_dn_zmax+i, hub_dn_zmax+j, dn_in_zmax+j, dn_in_zmax+i))


    #  DOWNSTREAM HUB FILL: 12-block butterfly mesh

    sq_dn_zmax = add_sq(z_max)
    sq_dn_far  = add_sq(z_downstream)

    for a, b, c, d in _CTR:
        blk = (sq_dn_zmax+a, sq_dn_zmax+b, sq_dn_zmax+c, sq_dn_zmax+d,
               sq_dn_far+a,  sq_dn_far+b,  sq_dn_far+c,  sq_dn_far+d)
        blocks.append(("downstreamZone", blk,
                       (cells_circ, cells_circ, cells_downstream),
                       (1, 1, grading_downstream)))

    for i in range(n):
        j  = (i+1) % n
        si = sq_perm[i]
        sj = sq_perm[j]
        blk = (sq_dn_zmax+si, hub_dn_zmax+i, hub_dn_zmax+j, sq_dn_zmax+sj,
               sq_dn_far+si,  hub_dn_far+i,  hub_dn_far+j,  sq_dn_far+sj)
        blocks.append(("downstreamZone", blk,
                       (cells_hub_fill, cells_circ, cells_downstream),
                       (1, 1, grading_downstream)))

    # hubCapRear: z=z_max faces, outward normal = −z (toward turbine outlet)
    # Reversed winding relative to hubCapFront
    bnd["hubCapRear"] = []
    for a, b, c, d in _CTR:
        bnd["hubCapRear"].append((sq_dn_zmax+a, sq_dn_zmax+d, sq_dn_zmax+c, sq_dn_zmax+b))
    for i in range(n):
        j  = (i+1) % n
        si, sj = sq_perm[i], sq_perm[j]
        bnd["hubCapRear"].append((sq_dn_zmax+sj, hub_dn_zmax+j, hub_dn_zmax+i, sq_dn_zmax+si))

    # Outlet z=z_downstream: outward normal = +z (away from domain)
    for a, b, c, d in _CTR:
        bnd["outlet"].append((sq_dn_far+a, sq_dn_far+b, sq_dn_far+c, sq_dn_far+d))
    for i in range(n):
        j  = (i+1) % n
        si, sj = sq_perm[i], sq_perm[j]
        bnd["outlet"].append((sq_dn_far+si, hub_dn_far+i, hub_dn_far+j, sq_dn_far+sj))

    print(f"Domain: {len(verts)} verts, {len(blocks)} blocks, {len(edges)} edges")
    return dict(vertices=verts, blocks=blocks, edges=edges, boundaries=bnd)


# ══════════════════════════════════════════════════════════════
#  WEDGE BOUNDARY EXTRACTION
# ══════════════════════════════════════════════════════════════

def build_wedge_boundaries(params, vertices, blocks, ogrid_faces):
    """
    Extract boundary patches from the rotating wedge + ogrid block list.

    Finds all unshared hex faces then classifies by geometry:
      rotatingAMI    — faces at r ≈ r_wedge (AMI with fixedAMI)
      turbineInlet   — faces at z = z_levels[0]
      turbineOutlet  — faces at z = z_levels[-1]
      turbineHubWall — faces at r ≈ r_hub
      sectorLeft_k   — left radial boundary of wedge k (cyclic)
      sectorRight_k  — right radial boundary of wedge k (cyclic)
      cylinders      — ogrid outer tube faces (AMI with bladeOuterCylinder)
    """
    from collections import defaultdict

    R      = params["r_wedge"]
    Rh     = params["r_hub"]
    z0     = params["z_levels"][0]
    z_max  = params["z_levels"][-1]
    N      = params.get("N", 3)
    theta1 = 2.0 * math.pi / N

    plane_s = [math.sin(k * theta1) for k in range(N)]
    plane_c = [math.cos(k * theta1) for k in range(N)]

    cut_verts = set()
    for F in ogrid_faces:
        cut_verts.update([F["v0"], F["v5"], F["v4"]])

    # All 6 faces of a hex block by local vertex indices
    hex_face_idx = [
        (0,3,2,1), (4,5,6,7), (0,1,5,4),
        (2,3,7,6), (0,4,7,3), (1,2,6,5),
    ]

    # Count face appearances — boundary faces appear exactly once
    face_count = defaultdict(int)
    face_data  = {}
    for blk in blocks:
        for fidx in hex_face_idx:
            face = tuple(blk[i] for i in fidx)
            key  = tuple(sorted(face))
            face_count[key] += 1
            face_data[key]   = face

    bnd_faces = [face_data[k] for k, c in face_count.items() if c == 1]

    result = {
        "rotatingAMI": [], "turbineInlet": [], "turbineOutlet": [],
        "turbineHubWall": [], "cylinders": [],
    }
    for k in range(N):
        result[f"sectorLeft_{k}"]  = []
        result[f"sectorRight_{k}"] = []

    PLANE_TOL = 1e-4 # relative tolerance for sector plane check 

    for face in bnd_faces:
        zs      = [vertices[v][2] for v in face]
        xs      = [vertices[v][0] for v in face]
        ys      = [vertices[v][1] for v in face]
        rs      = [math.sqrt(x**2 + y**2) for x, y in zip(xs, ys)]
        has_cut = any(v in cut_verts for v in face)  # ogrid faces share verts with the cut
        max_r   = max(rs) if rs else 1.0             # used to scale plane tolerance by face distance from axis


        #Classify faces by geometry. Start with easiest faces to identify first, working down chain
        
        if all(abs(z - z0) < 0.1 for z in zs):
            result["turbineInlet"].append(face)
        elif all(abs(z - z_max) < 0.1 for z in zs):
            result["turbineOutlet"].append(face)
        elif all(abs(r - R) < 1.5 for r in rs):
            result["rotatingAMI"].append(face)   # loose tolerance — ogrid vertices can sit slightly inside the AMI cylinder
        elif all(r < Rh + 0.5 for r in rs):
            result["turbineHubWall"].append(face)
        else:
            # remaining faces must lie on a sector cut plane or be ogrid cylinder faces
            classified = False
            for k in range(N):
                s_k, c_k = plane_s[k], plane_c[k]
                  # point (x,y) lies on plane k if x*sin(k*theta) - y*cos(k*theta) == 0
                residuals = [abs(x*s_k - y*c_k) for x, y in zip(xs, ys)]
                if all(res < PLANE_TOL * max(max_r, 1.0) for res in residuals):
                                    # face is on plane k — use face normal to decide which side
                    v0 = vertices[face[0]]
                    v1 = vertices[face[1]]
                    v2 = vertices[face[2]]
                    d1 = (v1[0]-v0[0], v1[1]-v0[1], v1[2]-v0[2])
                    d2 = (v2[0]-v0[0], v2[1]-v0[1], v2[2]-v0[2])
                    nx = d1[1]*d2[2] - d1[2]*d2[1]
                    ny = d1[2]*d2[0] - d1[0]*d2[2]
                    dot = nx*s_k + ny*(-c_k)
                    if dot > 0:
                        result[f"sectorLeft_{k}"].append(face)
                    else:
                        result[f"sectorRight_{(k-1)%N}"].append(face)
                    classified = True
                    break
            if not classified and not has_cut:
                result["cylinders"].append(face)

    for name, faces in result.items():
        if faces:
            print(f"  wedge {name}: {len(faces)} faces")

  #  for k in range(N):
    #    nl = len(result[f"sectorLeft_{k}"])
     #   nr = len(result[f"sectorRight_{(k-1)%N}"])
      #  if nl != nr:
       #     print(f"  WARNING: sectorLeft_{k} ({nl}) ≠ sectorRight_{(k-1)%N} ({nr})")

    return result



#  DOMAIN INDEX OFFSET


def offset_domain(domain, off):
    """
    Shift all vertex indices in domain_data by off to ensure correct vertex indices.

    Call after wedge vertivces are finalised
    """
    blocks_out = []
    for zone, blk, cells, grading in domain["blocks"]:
        blocks_out.append((zone, tuple(v+off for v in blk), cells, grading))

    edges_out = []
    for e in domain["edges"]:
        parts = e.strip().split()
        if parts[0] == "arc":
            v0, v1 = int(parts[1])+off, int(parts[2])+off
            rest = " ".join(parts[3:])
            edges_out.append(f"    arc {v0} {v1} {rest}")
        else:
            edges_out.append(e)

    bnd_out = {
        name: [tuple(v+off for v in f) for f in faces]
        for name, faces in domain["boundaries"].items()
    }

    return dict(vertices=domain["vertices"], blocks=blocks_out,
                edges=edges_out, boundaries=bnd_out)


#   OPTIONAL CELL COUNT SUMMARY


def print_cell_budget(wedge_blocks, domain_data, blade_blocks, n_blade_repeat=3):
    """
    Print a cell count breakdown by zone.

    wedge_blocks   : list of 8-tuples (rotating zone)
    domain_data    : dict returned by build_domain (pre- or post-offset)
    blade_blocks   : list of 8-tuples for one blade
    n_blade_repeat : number of blades
    """
    print(f"\n{'─'*48}")
    print(f"  Cell budget summary")
    print(f"{'─'*48}")
    print(f"  Wedge blocks (rotating zone) : {len(wedge_blocks)} blocks")

    by_zone = {}
    for zone, blk, cells, grading in domain_data["blocks"]:
        by_zone.setdefault(zone, 0)
        by_zone[zone] += cells[0] * cells[1] * cells[2]

    for zone, total in sorted(by_zone.items()):
        print(f"  {zone:<28}: {total:>10,} cells")

    print(f"  Blade blocks (one blade)     : {len(blade_blocks)} blocks")
    print(f"  (×{n_blade_repeat} blades)")
    print(f"  Domain total                 : {sum(by_zone.values()):>10,} cells")
    print(f"{'─'*48}\n")


