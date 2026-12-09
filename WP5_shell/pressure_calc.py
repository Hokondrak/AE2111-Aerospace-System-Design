import numpy as np
import math


def hoop_stress(p, R, t):
    """Hoop (circumferential) stress [Pa] in a thin-walled cylinder."""
    return p * R / t


def axial_stress(p, R, t):
    """Axial (longitudinal) stress [Pa] in a closed thin-walled cylinder."""
    return p * R / (2 * t)


def von_mises_stress(p, R, t):
    """Von Mises equivalent stress [Pa] from the hoop and axial stresses (plane stress)."""
    sigma_h = hoop_stress(p, R, t)
    sigma_a = axial_stress(p, R, t)
    return np.sqrt(sigma_h**2 - sigma_h * sigma_a + sigma_a**2)


def von_mises_cap_hemispherical(p, R, t_cap):
    """Von Mises stress [Pa] in a hemispherical cap."""
    sigma = p * R / (2 * t_cap)
    return np.sqrt(sigma**2 - sigma * sigma + sigma**2)


def von_mises_cap_flat(p, R, t_cap, nu, edge="simply_supported"):
    """Maximum von Mises stress [Pa] in a flat circular cap of radius R."""
    if edge == "simply_supported":
        sigma_r = 3 * (3 + nu) * p * R**2 / (8 * t_cap**2)
        sigma_t = sigma_r
    elif edge == "clamped":
        sigma_r = 3 * p * R**2 / (4 * t_cap**2)
        sigma_t = nu * sigma_r
    else:
        raise ValueError("edge must be 'simply_supported' or 'clamped'")
    return np.sqrt(sigma_r**2 - sigma_r * sigma_t + sigma_t**2)


def pressure_check(L, R, t, p=5e5, sigma_y=393e6, SF=1.5):
    """
    Returns True if the cylinder wall thickness t withstands internal pressure p
    with safety factor SF against yielding (von Mises criterion).
    """
    if t <= 0 or R <= 0:
        return False

    sigma_vm = von_mises_stress(p, R, t)
    sigma_allow = sigma_y / SF
    return bool(sigma_vm <= sigma_allow) #True = passed the check so its good enough