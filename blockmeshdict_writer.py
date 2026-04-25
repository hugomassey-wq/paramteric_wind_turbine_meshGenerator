def write_domain_blockmeshdict(filepath,
                        wedge_verts, wedge_filler_blocks, wedge_ogrid_blocks,
                        wedge_edges, wedge_boundaries,
                        domain_data,
                        blade_verts, blade_blocks, blade_arcs, blade_splines,
                        blade_boundaries,
                        wedge_cells=(10, 10, 10),
                        wedge_grading_radial=5.0,
                        wedge_grading_radial_outer=None,
                        cells_blade_normal=25,
                        cells_blade_circ=1,
                        cells_blade_span=1,
                        grading_blade_normal=200.0,
                        N=3):
    """
    Write a single global blockMeshDict combining wedge + domain + blade meshes.

    Wedge filler block grading uses position-indexed lookup tables (_GX, _GY)
    to apply different radial grading per block based on its location in the
    14-block wedge topology. Ogrid block grading uses _GZ_ogrid lookup.
    """
    off_domain = len(wedge_verts)
    off_blade  = off_domain + len(domain_data["vertices"])

    all_verts = list(wedge_verts) + list(domain_data["vertices"]) + list(blade_verts)

    # AMI patch pairs
    ami_pairs = {
        "rotatingAMI":           ("cyclicAMI", "fixedAMI"),
        "fixedAMI":              ("cyclicAMI", "rotatingAMI"),
        "turbineInlet":          ("cyclicAMI", "interfaceUpInner"),
        "interfaceUpInner":      ("cyclicAMI", "turbineInlet"),
        "interfaceTurbInOuter":  ("cyclicAMI", "interfaceUpOuter"),
        "interfaceUpOuter":      ("cyclicAMI", "interfaceTurbInOuter"),
        "turbineOutlet":         ("cyclicAMI", "interfaceDownInner"),
        "interfaceDownInner":    ("cyclicAMI", "turbineOutlet"),
        "interfaceTurbOutOuter": ("cyclicAMI", "interfaceDownOuter"),
        "interfaceDownOuter":    ("cyclicAMI", "interfaceTurbOutOuter"),
        "cylinders":             ("cyclicAMI", "bladeOuterCylinder"),
        "bladeOuterCylinder":    ("cyclicAMI", "cylinders"),
    }

    # Sector cyclic pairs to deal with wedge interfaces
    sector_cyclic = {}
    for k in range(N):
        left  = f"sectorLeft_{k}"
        right = f"sectorRight_{(k-1)%N}"
        sector_cyclic[left]  = right
        sector_cyclic[right] = left

    wall_patches = {"outerWalls", "upstreamWalls", "downstreamWalls",
                    "turbineHubWall", "hubCapFront", "hubCapRear",
                    "blade_0", "blade_1", "blade_2"}

    # Merge all boundary faces from the three regions
    all_bnd = {}
    for name, faces in wedge_boundaries.items():
        all_bnd.setdefault(name, []).extend(faces)
    for name, faces in domain_data["boundaries"].items():
        all_bnd.setdefault(name, []).extend(faces)
    for name, faces in blade_boundaries.items():
        all_bnd.setdefault(name, []).extend(
            [tuple(v + off_blade for v in f) for f in faces])

    with open(filepath, 'w') as f:

        f.write("FoamFile\n{\n    version     2.0;\n    format      ascii;\n"
                "    class       dictionary;\n    object      blockMeshDict;\n}\n\n")


        f.write("vertices\n(\n")
        for i, (x, y, z) in enumerate(all_verts):
            f.write(f"    ({x:.8f} {y:.8f} {z:.8f})   // {i}\n")
        f.write(");\n\n")


        f.write("blocks\n(\n")
        wcx, wcy, wcz = wedge_cells
        g_in  = wedge_grading_radial
        g_out = wedge_grading_radial_outer if wedge_grading_radial_outer is not None \
                else round(1.0 / g_in, 8)

        # Per-position grading for the 14-block wedge topology to ensure consistency across edges
        # Cycles every 8 blocks for a
        # 3-wedge mesh with 2 z-layers = 84 filler blocks total before ogrid removal).
        _GX = [g_in, g_in, g_in,   1,   1,   1,   g_out, g_out]
        _GY = [g_in,   1,  g_out, g_in,  1, g_out,   1,   g_in]

        for idx, blk in enumerate(wedge_filler_blocks):
            gx = _GX[idx % 8]
            gy = _GY[idx % 8]
            f.write(f"    hex ({' '.join(map(str, blk))}) rotatingZone "
                    f"({wcx} {wcy} {wcz}) simpleGrading ({gx} {gy} 1)\n")

        # Ogrid block grading: gz varies by radial layer position
        # Pattern per side: [g_in]*4 inner layers, [1]*4 mid, [g_out]*4 outer
        _GZ_ogrid = [g_in]*4 + [1]*4 + [g_out]*4

        for idx, blk in enumerate(wedge_ogrid_blocks):
            gz = _GZ_ogrid[idx % 12]
            f.write(f"    hex ({' '.join(map(str, blk))}) rotatingZone "
                    f"({wcx} {wcy} {wcz}) simpleGrading (1 1 {gz})\n")


        for zone, blk, cells, grading in domain_data["blocks"]:
            cx, cy, cz = cells
            gx, gy, gz = grading
            f.write(f"    hex ({' '.join(map(str, blk))}) {zone} "
                    f"({cx} {cy} {cz}) simpleGrading ({gx} {gy} {gz})\n")

        # Blade blocks (offset applied here to esnure correct global indices)
        for blk in blade_blocks:
            blk_off = tuple(v + off_blade for v in blk)
            f.write(f"    hex ({' '.join(map(str, blk_off))}) rotatingZone "
                    f"({cells_blade_normal} {cells_blade_circ} {cells_blade_span}) "
                    f"simpleGrading (1 {grading_blade_normal} 1)\n")

        f.write(");\n\n")


        f.write("edges\n(\n")
        for line in wedge_edges:
            f.write(line + "\n")
        f.write("\n    // domain edges\n")
        for line in domain_data["edges"]:
            f.write(line + "\n")
        f.write("\n    // blade edges\n")
        for g0, g1, mid in blade_arcs:
            f.write(f"    arc {g0+off_blade} {g1+off_blade} "
                    f"({mid[0]:.8f} {mid[1]:.8f} {mid[2]:.8f})\n")
        for g0, g1, pts in blade_splines:
            f.write(f"    spline {g0+off_blade} {g1+off_blade}\n    (\n")
            for pt in pts:
                f.write(f"        ({pt[0]:.8f} {pt[1]:.8f} {pt[2]:.8f})\n")
            f.write("    )\n")
        f.write(");\n\n")


        f.write("boundary\n(\n")
        for name, faces in all_bnd.items():
            if not faces:
                continue
            if name in ami_pairs:
                ptype, neighbour = ami_pairs[name]
                f.write(f"    {name}\n    {{\n")
                f.write(f"        type {ptype};\n")
                f.write(f"        neighbourPatch {neighbour};\n")
                f.write(f"        transform noOrdering;\n")
            elif name in sector_cyclic:
                neighbour = sector_cyclic[name]
                f.write(f"    {name}\n    {{\n")
                f.write(f"        type cyclic;\n")
                f.write(f"        neighbourPatch {neighbour};\n")
                f.write(f"        transform rotational;\n")
                f.write(f"        rotationAxis (0 0 1);\n")
                f.write(f"        rotationCentre (0 0 0);\n")
            elif name in wall_patches:
                f.write(f"    {name}\n    {{\n        type wall;\n")
            else:
                f.write(f"    {name}\n    {{\n        type patch;\n")
            f.write(f"        faces\n        (\n")
            for face in faces:
                f.write(f"            ({' '.join(map(str, face))})\n")
            f.write(f"        );\n    }}\n\n")
        f.write(");\n\n")
        f.write("mergePatchPairs\n(\n);\n")

    print(f"Written to {filepath}")
    for name, faces in all_bnd.items():
        if faces:
            print(f"  {name}: {len(faces)} faces")


def write_blade_blockmeshdict(filepath, vertices, blocks, arcs, splines,
                              boundaries=None,
                              cells_normal=10, cells_circ=1, cells_span=1):
    """
    Write a standalone blockMeshDict for the blade mesh.
    
    All patches are written as 'patch' type; AMI pairing is configured
    after merging with wedge mesh
    """
    ami_patches = {"bladeOuterCylinder", "rotatingAMI"}
    
    with open(filepath, 'w') as f:
        f.write("FoamFile\n{\n    version     2.0;\n    format      ascii;\n"
                "    class       dictionary;\n    object      blockMeshDict;\n}\n\n")
        

        f.write("vertices\n(\n")
        for i, (x, y, z) in enumerate(vertices):
            f.write(f"    ({x:.8f} {y:.8f} {z:.8f})   // {i}\n")
        f.write(");\n\n")
        

        f.write("blocks\n(\n")
        for blk in blocks:
            f.write(f"    hex ({' '.join(map(str, blk))}) "
                    f"({cells_normal} {cells_circ} {cells_span}) "
                    f"simpleGrading (1 1 1)\n")
        f.write(");\n\n")
        

        f.write("edges\n(\n")
        for g0, g1, mid in arcs:
            f.write(f"    arc {g0} {g1} "
                    f"({mid[0]:.8f} {mid[1]:.8f} {mid[2]:.8f})\n")
        f.write("\n")
        for g0, g1, pts in splines:
            f.write(f"    spline {g0} {g1}\n    (\n")
            for pt in pts:
                f.write(f"        ({pt[0]:.8f} {pt[1]:.8f} {pt[2]:.8f})\n")
            f.write("    )\n")
        f.write(");\n\n")
        

        f.write("boundary\n(\n")
        if boundaries:
            for patch_name, faces in boundaries.items():
                if not faces:
                    continue
                patch_type = "patch" if patch_name in ami_patches else "wall"
                f.write(f"    {patch_name}\n    {{\n        type {patch_type};\n")
                f.write(f"        faces\n        (\n")
                for face in faces:
                    f.write(f"            ({' '.join(map(str, face))})\n")
                f.write(f"        );\n    }}\n")
        f.write(");\n\n")
        
        f.write("mergePatchPairs\n(\n);\n")
    
    print(f"Written to {filepath}")