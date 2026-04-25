"""
Multi-section blade mesh generator for wind turbine blades

Generates a blockMeshDict with Kármán-Trefftz airfoil profiles and user-defined
chord/twist distributions. Outputs N_sections layers × n blocks per layer.

Blade-local coordinate system (before transform_to_global):
  x = spanwise  (hub → tip)
  y = tangential (thickness)
  z = axial     (chord direction, offset from z_hub)
"""

import numpy as np
import math
from meshGenerator_final.blade_distribution_class import (BladeDistribution,
                                                           NREL_5MW, SIMPLE_LINEAR)
from meshGenerator_final.blockmeshdict_writer import write_blade_blockmeshdict

#  CORE GEOMETRY HELPERS


def generate_kt_airfoil(n_dense=256, n=1.90, b=1.0, radius=1.10, centre=0+0j):
    """
    Generate Kármán-Trefftz airfoil profile as dense point cloud.
    
    Returns complex array of airfoil coordinates
    """
    theta = np.linspace(0, 2 * np.pi, n_dense, endpoint=False)  # Generate n_dense evenly spaced points
    
    circle = centre + radius * np.exp(1j * theta)  # Use Euler's formula to build points in complex plane

    # Apply KT transform to circle
    airfoil = (n * b * ((circle + b)**n + (circle - b)**n) /
               ((circle + b)**n - (circle - b)**n))
    
    airfoil -= centre
    return airfoil


def generate_circle(n_dense=256, radius=1.0):
    """
    Generate circular profile for root sections at hub
    
    Returns complex points on a circle
    """
    theta = np.linspace(0, 2 * np.pi, n_dense, endpoint=False)
    return radius * np.exp(1j * theta)


def scale_to_fit(points, r_cutout, fill_fraction=0.7):
    """
    Scale profile to fit inside cutout radius.  Allow some fill factor margin.
    
    Returns scaled points and the scale factor used.
    """
    max_r = np.max(np.abs(points))  # USe magnitude to find furthest point from centre
    if max_r < 1e-12:
        return points, 1.0

    # Determine scaling factor to use to ensure airfoil shape fits within the cutout circle
    scale = (r_cutout * fill_fraction) / max_r
    return points * scale, scale


def select_block_indices(n_dense, n_blocks=16):
    """Pick evenly spaced points for block vertices surrounding airfoil"""
    
    return np.round(np.linspace(0, n_dense, n_blocks, endpoint=False)).astype(int)


def generate_outer_ring(n_blocks, r_cutout):
    """
    Generate outer circle boundary that sits on AMI interface.
    
    Returns corner vertices and midpoints (for arcs) as arrays in y-z plane.
    """
    angles = np.linspace(0, 2 * np.pi, n_blocks, endpoint=False) #Divide circles into the n_blocks angles

    # Generate corner points for circular ring and combine them into y,z plane
    corners = np.column_stack([r_cutout * np.sin(angles),
                               r_cutout * np.cos(angles)])

    # Generate angles that lie between corner points
    angles_mid = angles + np.pi / n_blocks
    # Store these midpoints for arcs
    midpoints = np.column_stack([r_cutout * np.sin(angles_mid),
                                 r_cutout * np.cos(angles_mid)])
    return corners, midpoints


#  FULL BLADE MESH GENERATION

def build_full_blade(
    params,
    distribution=None,
    r_cutout_layers=None,
    n_sections=20,
    n_blocks=16,
    n_dense=256,
    kt_n=1.90,
    kt_b=1.0,
    radius_root=1.10,
    radius_thick=1.15,
    radius_tip=1.05,
    max_thickness_fraction=0.3,
    centre_start=-0.08+0.08j,
    centre_end=-0.03-0.04j,
    max_chord=4.65,
    fill_fraction=0.7,
    blade_tip_x=None,
    collective_pitch=0.0
):
    """
    Build a full 3D blade mesh section by section.
    
    Each section is a Kármán-Trefftz airfoil (or circle for root) with n_blocks 
    circumferential blocks, arranged between z_levels[0] and z_levels[-1].
    
    Args:
        params: mesh parameters dict
        distribution: BladeDistribution object (defaults to NREL_5MW)
        r_cutout_layers: optional list of per-layer cutout radii (if None, use params['r_cutout'])
        n_sections: number of spanwise layers
        n_blocks: circumferential blocks per section
        collective_pitch: pitch angle applied to all sections (degrees)
    
    Returns: Blade vertices, blocks, arcs, splines in blade-local coordinates
    """

    # Use NREL 5MW paramters as default. Replace with any blade of interest
    if distribution is None:
        distribution = NREL_5MW

    # Extract mesh paramters
    r_hub = params["r_hub"]
    r_cutout = params["r_cutout"]
    r_wedge = params["r_wedge"]
    z_levels = params["z_levels"]

    # Extend blade tip to wedge boundary
    if blade_tip_x is None:
        blade_tip_x = r_wedge
    
    nb = n_blocks    # number of circumferential blocks
    nz = len(z_levels)   
    verts_per_section = 2 * nb  # vertices per station (airfoil + outer ring)
    

    x_stations = np.linspace(r_hub, blade_tip_x, n_sections) # Create evenly spaced positions along the blade
    span_frac = (x_stations - r_hub) / (blade_tip_x - r_hub) # normalise span for 0 at root and 1 at the tip
    
    # Define distribution properties at each station 
    twist_deg = distribution.twist_at_span(span_frac)
    chord_factors = distribution.chord_at_span(span_frac)
    num_root_sections = distribution.num_root_cylinders(n_sections)
    
    # Normalise the chord so maximum occurs at 1.0, preserving the chord shape
    taper = chord_factors / np.max(chord_factors)
    
    radii = np.zeros(n_sections)     # Initilaise radius array
    radii[:num_root_sections] = radius_root   # Root sectuons use constant radius

    
    n_remaining = n_sections - num_root_sections # airfoil sections
    
    if n_remaining > 0:
        frac_inc = max(1, int(max_thickness_fraction * n_remaining)) #fraction of blade where thickness increases
        frac_dec = n_remaining - frac_inc  #fraction of blade where thickness decreases

        # Radius increases from root and then decreases from max thickness towards tip
        rise = np.linspace(radius_root, radius_thick, frac_inc, endpoint=False)
        fall = np.linspace(radius_thick, radius_tip, max(1, frac_dec))

        # Combine the two to get final radius distribution along the full blade
        combined = np.concatenate([rise, fall])
        radii[num_root_sections:] = combined[:n_remaining]
    
    # Root sections are circular
    centres = np.zeros(n_sections, dtype=complex)
    centres[:num_root_sections] = 0 + 0j
    
    if n_remaining > 0:

        # Vary centre of transofmration as defined by the user in centre_start and centre_end
        cx = np.linspace(centre_start.real, centre_end.real, n_remaining)
        cz = np.linspace(centre_start.imag, centre_end.imag, n_remaining)
        for j in range(num_root_sections, n_sections):
            centres[j] = complex(cx[j - num_root_sections],
                                cz[j - num_root_sections])
    
    # Introduce variable cutout radius along span (facilitates larger airfoil chord past root section constraint)
    if r_cutout_layers is not None and len(r_cutout_layers) == 4:

        # Map span positions to the cutout radius
        ogrid_r = np.array(params.get("ogrid_r_positions", [r_hub, 0, 0, r_wedge]))
        ogrid_rc = np.array(r_cutout_layers)

        # Interpolates radius along the blade (tapered cylinder shape)
        r_per_station = np.interp(x_stations, ogrid_r[::-1], ogrid_rc[::-1])
    else:
        r_per_station = np.full(n_sections, r_cutout) #constant radius alternative

    
    #  BUILD VERTICES, STATION BY STATION

    
    vertices = []
    station_dense_yz = []
    station_block_idx = []
    station_midpoints = []
    station_R_surface = []


    # Rotate airfoil to face flow correctly
    BASELINE_ROTATION = math.radians(90.0) 

    #Loop through each cross section of the blade
    for k in range(n_sections):
        x = float(x_stations[k]) #spanwise x coordinate
        
        # Generate profile - circle for root sections, K-T everywhere else
        if k < num_root_sections:
            profile = generate_circle(n_dense, radii[k])
        else:
            profile = generate_kt_airfoil(n_dense, kt_n, kt_b,
                                         radii[k], centres[k])
        
        # Scale airfoil to fit within station cutout radius
        profile, _ = scale_to_fit(profile, float(r_per_station[k]), fill_fraction)
        
        # Apply taper (scale profile circumferentially and radially)
        profile *= taper[k]
        

        block_idx = select_block_indices(n_dense, nb)  # pick points for block corners
        airfoil_section = np.column_stack([np.imag(profile[block_idx]),
                                           np.real(profile[block_idx])]) # points used for blocks
        airfoil_dense = np.column_stack([np.imag(profile),
                                         np.real(profile)])  # dense points used for splines

        # At this point we have x, y, coordinates. Now we apply the blade specific pitch and twist
        
        # Apply twist - rotate in y-z plane
        
        theta = BASELINE_ROTATION - math.radians(twist_deg[k]) + math.radians(collective_pitch)
        c, s = math.cos(theta), math.sin(theta) 
        R_twist = np.array([[c, -s], [s, c]])   #rotation matrix
        airfoil_section = airfoil_section @ R_twist.T # Apply matrix multiplcation (.T for transposition to column vectors)
        airfoil_dense = airfoil_dense @ R_twist.T
        
        station_dense_yz.append(airfoil_dense) #store for later use in splines
        station_block_idx.append(block_idx)
        
        # Generate outer ring at this station's cutout radius
        outer_ring_yz, outer_midpoints_yz = generate_outer_ring(nb, float(r_per_station[k])) # create circular boundary
        outer_ring_yz = outer_ring_yz @ R_twist.T #apply identical rotation to airfoil points
        outer_midpoints_yz = outer_midpoints_yz @ R_twist.T
        station_midpoints.append(outer_midpoints_yz)  # store for later use in arcs
        
        # Steinmetz correction for blade root and blade tip
        if k == 0:  #root
            R_surface = r_hub
        elif k == n_sections - 1: #tip
            R_surface = blade_tip_x
        else:
            R_surface = None

        # Enfore points to lie on the cylinder
        def _stein_x(y_val, x_flat):
            if R_surface is not None:
                return math.sqrt(max(0.0, R_surface**2 - y_val**2))
            return x_flat
        
        # Get airfoil vertices (x, y, z)
        for i in range(nb):
            y_val = float(airfoil_section[i, 0])
            vertices.append((_stein_x(y_val, x), y_val, float(airfoil_section[i, 1])))

        # Add outer ring vertices (x, y, z)
        for i in range(nb):
            y_val = float(outer_ring_yz[i, 0])
            vertices.append((_stein_x(y_val, x), y_val, float(outer_ring_yz[i, 1])))
        
        station_R_surface.append(R_surface) # Identify which stations are forced onto cylinder surface (should be just root and tip)
    
    #  BUILD BLOCKS, ARCS, SPLINES FROM VERTICES

    
    blocks = []

    # Loop over adjacent sections (n-1 as 20 sections = 19 layers of blocks)
    for k in range(n_sections - 1):

        # build blocks connecting section k to k+1
        layer_blocks = _build_layer_blocks(nb,
                                          bot_offset=k * verts_per_section,
                                          top_offset=(k + 1) * verts_per_section)
        blocks.extend(layer_blocks)

    # Add outer ring arcs
    arcs = []
    for k in range(n_sections):
        x = float(x_stations[k])
        sec = k * verts_per_section + nb     #start at start of scetion and skip airfoil points (+ nb) ie start at index of outer ring vertices
        R_surf = station_R_surface[k]
        arcs.extend(_build_layer_arcs(nb, station_midpoints[k], sec, x, R_surf)) 

    # Add splines for airfoil edges
    splines = []
    for k in range(n_sections):
        x = float(x_stations[k])
        sec = k * verts_per_section  # start at airfoil vertices
        R_surf = station_R_surface[k]
        
        # use block points and dense points to create smooth edges that trace airfoil geometry
        splines.extend(_build_layer_splines(nb, n_dense, station_block_idx[k], 
                                           station_dense_yz[k], sec, x, R_surf))
    
    return vertices, blocks, arcs, splines



#  COORDINATE TRANSFORM


def transform_to_global(vertices, arcs, splines, alpha_deg, z_hub):
    """
    Transform blade-local (x, y, z) to turbine global frame.
    
    Rotates (x, y) by alpha around z-axis, shifts z by z_hub.
    """
    alpha = math.radians(alpha_deg)
    cos_a, sin_a = math.cos(alpha), math.sin(alpha)


    #Function for a 2D rotation about the x-axis and shift the z coordinate
    def transform(x, y, z):
        return (x*cos_a - y*sin_a, x*sin_a + y*cos_a, z + z_hub)

    # Apply transformation to vertices, arcs, splines
    t_verts = [transform(*v) for v in vertices] 
    t_arcs = [(g0, g1, transform(*mid)) for g0, g1, mid in arcs]
    t_splines = [(g0, g1, [transform(*pt) for pt in pts])
                 for g0, g1, pts in splines]
    
    return t_verts, t_arcs, t_splines



#  MULTI-BLADE ASSEMBLY


def build_all_blades(params, **blade_kwargs):
    """
    Build N blades and transform each to its azimuthal position.
    
    Returns (vertices, blocks, arcs, splines, boundaries) in global coordinates.
    Patches are merged across blades:
      - blade_0/1/2: individual blade walls
      - bladeOuterCylinder: all outer rings (single AMI patch)
      - rotatingAMI: all tip end-caps
    """
    
    N = params["N"]
    z_levels = params["z_levels"]
    z_hub = z_levels[len(z_levels) // 2]
    theta1 = 360.0 / N
    
    use_nrel = blade_kwargs.get("distribution", NREL_5MW)
    
    all_verts, all_blocks = [], []
    all_arcs, all_splines = [], []
    all_boundaries = {
        "bladeOuterCylinder": [],
        "rotatingAMI": [],
        "turbineHubWall": [],
    }

    # Loop over each blade
    for w in range(N):
        alpha = w * theta1
        
        verts, blocks, arcs, splines = build_full_blade(params, **blade_kwargs) # build singular blade
        verts, arcs, splines = transform_to_global(verts, arcs, splines, alpha, z_hub)  # rotate blades
        
        offset = len(all_verts) # track how many vertices already exist
        all_verts.extend(verts)
        all_blocks.extend([tuple(v + offset for v in blk) for blk in blocks]) # offset ensures blocks are refrencing their correct global vertices
        all_arcs.extend([(g0 + offset, g1 + offset, mid)
                        for g0, g1, mid in arcs])
        all_splines.extend([(g0 + offset, g1 + offset, pts)
                           for g0, g1, pts in splines])
        
        n_sections = blade_kwargs.get("n_sections", 20)
        n_blocks = blade_kwargs.get("n_blocks", 16)
        patches = build_blade_boundaries(n_sections, n_blocks, vert_offset=offset)
        
        all_boundaries[f"blade_{w}"] = patches["blade"] #each blade gets its own wall patch
        all_boundaries["bladeOuterCylinder"].extend(patches["outerCylinder"]) #all outer ring faces merged into one AMI patch
        all_boundaries["rotatingAMI"].extend(patches["tipFaces"]) #add blade tip faces to the rotatingAMI patch
        all_boundaries["turbineHubWall"].extend(patches["rootFaces"])  #add root faces to the turbine hub (no front or back cap)
    
    #n_total_blocks = len(all_blocks)
    #print(f"\nTotal: {len(all_verts)} vertices, {n_total_blocks} blocks")
    
    return all_verts, all_blocks, all_arcs, all_splines, all_boundaries



#  BOUNDARY PATCHES


def build_blade_boundaries(n_sections, n_blocks, vert_offset=0):
    """
    Extract boundary faces from blade hex blocks.
    
    Returns dict with:
      - blade: airfoil surface (wall)
      - outerCylinder: outer ring faces (AMI with ogrid)
      - tipFaces: tip end-caps (AMI with fixedAMI)
      - rootFaces: root end-caps (wall)
    """
    nb = n_blocks
    verts_per_section = 2 * nb
    
    blade_faces = []
    outer_faces = []
    tip_faces = []
    root_faces = []
    
    # Loop over spanwise stations
    for k in range(n_sections - 1):
        # Loop over circumferential vertices around the airfoil and ring
        for i in range(nb):
            j = (i + 1) % nb  # wrap around circular array
            bot = vert_offset + k * verts_per_section  #starting vertex of bottom section (k) in global list
            top = vert_offset + (k + 1) * verts_per_section #starting vertex of top section (k+1) in global list
            
            blade_faces.append((bot + i, bot + j, top + j, top + i)) # create a quad connecting airfoil vertices in top and bottom sections
            outer_faces.append((bot + nb + i, top + nb + i,
                               top + nb + j, bot + nb + j))          # create a quad connecting outer ring vertices in top and bottom sections
     
    # Tip end-cap
    tip_base = vert_offset + (n_sections - 1) * verts_per_section  #first vertex index of the last section
    for i in range(nb):
        j = (i + 1) % nb
        tip_faces.append((tip_base + i, tip_base + j,
                         tip_base + nb + j, tip_base + nb + i))
    
    # Blade root end-cap
    root_base = vert_offset
    for i in range(nb):
        j = (i + 1) % nb
        root_faces.append((root_base + i, root_base + nb + i,
                          root_base + nb + j, root_base + j))
    
    return {
        "blade": blade_faces,
        "outerCylinder": outer_faces,
        "tipFaces": tip_faces,
        "rootFaces": root_faces
    }



#  BLOCKMESH HELPERS


def _build_layer_blocks(nb, bot_offset, top_offset):
    """
    Build n_blocks hex blocks between two adjacent station layers.
    
    Block winding: (a_i, a_j, c_j, c_i, a_i_top, a_j_top, c_j_top, c_i_top)

    bottom face: bot_i, bot_j, bot_j_outer, bot_i_outer
    top face:    top_i, top_j, top_j_outer, top_i_outer
    """
    blocks = []
    # Loop over each circumferential point
    for i in range(nb):
        j = (i + 1) % nb
        blk = (bot_offset + i,
               bot_offset + j,
               bot_offset + nb + j,
               bot_offset + nb + i,
               top_offset + i,
               top_offset + j,
               top_offset + nb + j,
               top_offset + nb + i)
        blocks.append(blk)
    return blocks


def _build_layer_arcs(nb, midpoint_yz, sec, x_pos, R_surface=None):
    """
    Build arc edges for outer ring at a given station.
    
    If R_surface is not None, arc midpoints are projected onto that
    cylinder surface
    """
    arcs = []
    for i in range(nb):
        j = (i + 1) % nb

        # Extract y, z coordinates of midpoint for each arc
        y_mid = float(midpoint_yz[i, 0])
        z_mid = float(midpoint_yz[i, 1])

        # Steinmetz
        if R_surface is not None:
            x_mid = math.sqrt(max(0.0, R_surface**2 - y_mid**2))
        else:
            x_mid = x_pos
        
        arcs.append((sec + i, sec + j, (x_mid, y_mid, z_mid)))
    
    return arcs


def _build_layer_splines(nb, n_dense, block_idx, dense_yz, sec, x_pos, R_surface=None):
    """
    Build spline edges for airfoil profile at a given station.
    
    If R_surface is not None, spline points are projected onto that
    cylinder surface
    """
    splines = []
    for i in range(nb):
        j = (i + 1) % nb
        idx_a = block_idx[i]
        idx_b = block_idx[j]  #indices of vertices in the dense airfoil array
        
        # Collect intermediate point indices between selected block points
        if idx_b > idx_a:
            intermediates = list(range(idx_a + 1, idx_b))
        else:
            intermediates = (list(range(idx_a + 1, n_dense)) +
                            list(range(0, idx_b)))

        # Skip if there aren't enough points to make a spline
        if len(intermediates) < 2:
            continue
        
        # Limit to maximum of 8 spline points
        if len(intermediates) > 8:
            step = len(intermediates) / 8
            intermediates = [intermediates[int(k * step)] for k in range(8)]
        
        pts = []
        for k in intermediates:
            y_val = float(dense_yz[k, 0])
            z_val = float(dense_yz[k, 1])  #convert dense spoints to 3D coordinates
            
            if R_surface is not None:
                x_val = math.sqrt(max(0.0, R_surface**2 - y_val**2))
            else:
                x_val = x_pos
            
            pts.append((x_val, y_val, z_val))
        
        splines.append((sec + i, sec + j, pts))
    
    return splines
