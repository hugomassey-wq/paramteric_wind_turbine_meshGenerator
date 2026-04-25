"""
Point on Steinmetz curve for hub/blade cylinder intersection.

The Steinmetz curve arises where the hub cylinder (x²+y² = R²) intersects
a blade cylinder (axis pointing radially at angle α).  Parametrised by φ:
  x_along(φ) = √(R² − r²·sin²φ)   along blade axis
  y_perp(φ)  = sign · r·sin(φ)      perpendicular to blade axis
  z(φ)       = z_hub + r·cos(φ)     axial

φ = 0°  → top  (z = z_hub + r)
φ = 90° → equator (z = z_hub)
φ = 180°→ bottom (z = z_hub − r)
"""

import math


def blade_point(phi_deg, alpha, sign, r_hub, r_cutout, z_hub):
    """
    Point on the Steinmetz curve.

    phi_deg  : angle around blade axis (0°=top, 90°=equator, 180°=bottom)
    alpha    : blade axis azimuthal angle (radians)
    sign     : +1 or −1 (right / left side of blade)
    r_hub    : hub cylinder radius
    r_cutout : blade cylinder radius  (must be ≤ r_hub)
    z_hub    : axial centre of blade cutout
    """
    phi = math.radians(phi_deg)

    # distance along blade axis from hub centre to the intersection curve
    x_along = math.sqrt(max(0.0, r_hub**2 - r_cutout**2 * math.sin(phi)**2))
    
    y_perp  = sign * r_cutout * math.sin(phi)  # perpendicular offset from blade axis - right (+1) or left (−1)
    z       = z_hub + r_cutout * math.cos(phi)

    # rotate from blade-local (along, perp) into global (x, y) using blade azimuth alpha
    x = x_along * math.cos(alpha) - y_perp * math.sin(alpha)
    y = x_along * math.sin(alpha) + y_perp * math.cos(alpha)
    return (x, y, z)