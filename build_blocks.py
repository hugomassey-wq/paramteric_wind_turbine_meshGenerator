import numpy as np

# Use triple product to check volume sign (+ is correct orietation)
def hex_volume(vertices, blk):
    """
    Compute signed volume proxy for a hex block.
    Positive → correct orientation
    Negative → inside-out
    """
    v = np.array([vertices[i] for i in blk])
    return np.dot(
        np.cross(v[1] - v[0], v[3] - v[0]),
        v[4] - v[0]
    )


# Shouldn't need to be used anymore as block connectivity is correct. Left as backup for debugging
def fix_hex_orientation(blk, vertices):
    """
    Ensure hex block has positive orientation.
    If not, swap (1↔3) and (5↔7).
    """
    if hex_volume(vertices, blk) > 0:
        return blk

    b = list(blk)
    b[1], b[3] = b[3], b[1]
    b[5], b[7] = b[7], b[5]
    return tuple(b)


def build_blocks_layers(topo, params, local_to_global, global_vertices):
    """
    Build global blocks from wedge-local topology
    across ALL z-layers.
    """

    #Extract key paramteters from topology
    blocks_wedge = topo["blocks_wedge"]
    n2d = topo["n_vertices"]
    N = params["N"]
    nz = len(params["z_levels"])

    blocks_all = []

    # Adapt based on desired number of blocks
    assert len(blocks_wedge) == 14
    assert n2d == len(topo["vertex_labels"])
    assert nz >= 2 #Must be 2 layers thick for o-grid topology remap


    #Loop over all wedges
    for w in range(N):
        for k in range(nz - 1):  # layer pairs
            for blk in blocks_wedge:
                blk_global = (
                    *(local_to_global[(w, k,   i)] for i in blk),
                    *(local_to_global[(w, k+1, i)] for i in blk), #create blocks from adjacent layers
                )

                blk_fixed = fix_hex_orientation(blk_global, global_vertices)
                blocks_all.append(blk_fixed)

    return blocks_all

