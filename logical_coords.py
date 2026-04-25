def slide_point_u_towards(label_from, label_to, alpha, u_map):
    """
    Move label_from toward label_to in logical u only.

    alpha = 0 → no movement
    alpha = 1 → same u as label_to
    """

    u_from = u_map[label_from]
    u_to   = u_map[label_to]

    u_map[label_from] = u_from + alpha * (u_to - u_from)

def slide_point_v_towards(label_from, label_to, alpha, v_map):
    """
    Move label_from toward label_to in logical v only.

    alpha = 0 → no movement
    alpha = 1 → same v as label_to
    """

    v_from = v_map[label_from]
    v_to   = v_map[label_to]

    v_map[label_from] = v_from + alpha * (v_to - v_from)


def assign_logical_coordinates(points, top_sequence, d_override=None):

    """
    Assign logical coordinates (u,v) to each point label. u and v vary from [0,1]

    - v gives the vertical position from bottom (0) to top (1)
    - u gives the horizontal position from left (0) to right (1)
    - manual overrides are applied to fix exterior points (to achieve wedge shape)
    - point D is overrided to reduce hub size (WIP)

    """

    rows = {}

    #Group points by row (i.e. by y coordinate)
    for lbl, (x, y) in points.items():
        rows.setdefault(y, []).append(lbl)
    
    u_map = {}    
    v_map = {}

    y_sorted = sorted(rows.keys())
    n_rows = len(y_sorted)

    for j, y in enumerate(y_sorted):
        v_val = 0.0 if n_rows == 1 else j / (n_rows - 1)

        # sort from left to right by x coordinate
        row_labels = sorted(rows[y], key=lambda lbl: points[lbl][0])
        n_in_row = len(row_labels)

        for i, lbl in enumerate(row_labels):
            if n_in_row == 1:
                u_val = 0.5  #if a row only one contains one point
            else:
                u_val = i / (n_in_row - 1)

            u_map[lbl] = u_val
            v_map[lbl] = v_val

    # topo["top_sequence"] = ["J","O","S","V","U","R","N"]
    # assign v =1 to all points in top_sequence and u = 1/len(top_sequence)
    if top_sequence is not None:
        n_top = len(top_sequence)
        for i, lbl in enumerate(top_sequence):
            u_map[lbl] = 0.0 if n_top == 1 else i / (n_top - 1)
            v_map[lbl] = 1.0
    
    return u_map, v_map

def apply_u_and_v_slides(u, v):

    "Custom logical coordinate slides to improve cell quality and block spacing - adpat for desired spacing"
    
    # outer boundary shaping
    slide_point_u_towards("R", "N", 0.6, u)
    slide_point_u_towards("M", "I", 0.55, u)
    slide_point_u_towards("H", "E", 0.55, u)
    slide_point_u_towards("O", "J", 0.6, u)
    slide_point_u_towards("K", "F", 0.55, u)
    slide_point_u_towards("G", "C", 0.55, u)

    # radial spacing at cut edges
    slide_point_v_towards("I", "N", 0.2, v)
    slide_point_v_towards("E", "I", 0.4, v)
    slide_point_v_towards("F", "J", 0.2, v)
    slide_point_v_towards("C", "F", 0.4, v)

    # hub region aspect ratio
    slide_point_v_towards("C", "A", 0.2, v)
    slide_point_v_towards("G", "D", 0.3, v)
    slide_point_v_towards("E", "B", 0.2, v)
    slide_point_v_towards("H", "D", 0.3, v)
    slide_point_v_towards("C", "A", 0.15, v)
    slide_point_v_towards("E", "B", 0.15, v)

    # mid-region lateral symmetry
    slide_point_u_towards("G", "L", 0.2, u)
    slide_point_u_towards("H", "L", 0.2, u)
    slide_point_v_towards("L", "G", 0.8, v)