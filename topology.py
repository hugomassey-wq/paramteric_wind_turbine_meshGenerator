def make_wedge_topology():
    """
    Topology of a singular wedge and top sequence
    """

    topo = {}

    topo["points"] = {
        "A": (-1, 0), "B": ( 1, 0),
        "C": (-2, 1), "D": ( 0, 0.5), "E": ( 2, 1),
        "F": (-3, 2), "G": (-1, 2), "H": ( 1, 2), "I": ( 3, 2),
        "J": (-4, 3), "K": (-2, 3), "L": ( 0, 3), "M": ( 2, 3), "N": ( 4, 3),
        "O": (-3, 4), "P": (-1, 4), "Q": ( 1, 4), "R": ( 3, 4),
        "S": (-2, 5), "T": ( 0, 5), "U": ( 2, 5),
        "V": (0, 6),
    }

    topo["adjacency"] = {
        "A": ["C", "D"], "B": ["D", "E"],
        "C": ["A", "F", "G"], "D": ["A", "B", "G", "H"], "E": ["B", "H", "I"],
        "F": ["C", "J", "K"], "G": ["C", "D", "K", "L"],
        "H": ["D", "E", "L", "M"], "I": ["E", "M", "N"],
        "J": ["F", "O"], "K": ["F", "G", "O", "P"],
        "L": ["G", "H", "P", "Q"], "M": ["H", "I", "Q", "R"],
        "N": ["I", "R"],
        "O": ["J", "K", "S"], "P": ["K", "L", "S", "T"],
        "Q": ["L", "M", "T", "U"], "R": ["M", "N", "U"],
        "S": ["O", "P", "V"], "T": ["P", "Q", "V"],
        "U": ["Q", "R", "V"],
        "V": ["S", "T", "U"],
    }

    topo["vertex_labels"] = [
        "A","B",
        "C","D","E",
        "F","G","H","I",
        "J","K","L","M","N",
        "O","P","Q","R",
        "S","T","U",
        "V"
    ]

    topo["top_sequence"] = ["J","O","S","V","U","R","N"]

    # Define block connectivity explicitly with consistent ordering of vertices
    topo["blocks_wedge"] = [
    (1, 3, 7, 4),
    (4, 7, 12, 8),
    (8, 12, 17, 13),

    (3, 6, 11, 7),
    (7, 11, 16, 12),
    (12, 16, 20, 17),

    (6, 10, 15, 11),
    (11, 15, 19, 16),
    (16, 19, 21, 20),

    (15, 18, 21, 19),
    (10, 14, 18, 15),

    (0, 2, 6, 3),
    (2, 5, 10, 6),
    (5, 9, 14, 10),
]

    # cut edges
    topo["right_edges"] = [1, 4, 8, 13]
    topo["left_edges"]  = [0, 2, 5, 9]

    topo["n_vertices"] = len(topo["vertex_labels"])

    return topo
