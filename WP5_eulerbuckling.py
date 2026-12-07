import math

#STRESSES

def critical_euler_buckling_stress(E, I, A, L):
    return math.pi**2 * E * I / (A * L**2)

def allowable_stress(Fmax, safety_factor, cross_sectional_area):
    return Fmax * safety_factor / cross_sectional_area


#FOR a HOLLOW CYLINDER:

def hollow_cyl_I(r_inner, r_outer):
    return math.pi * (r_outer**4 - r_inner**4) / 4

def hollow_cyl_Area(r_inner, r_outer):
    return math.pi*r_outer**2 - math.pi*r_inner**2


#THIN WALLED APPROXIMATION:

def thinwalled_cyl_I(R, t):
    return math.pi * R**3 * t

def thinwalled_cyl_Area(R, t):
    return 2*math.pi*R*t



print(hollow_cyl_Area(25, 26), thinwalled_cyl_Area(25.5, 1))

import numpy as np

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

def thickness_von_mises(p, R, sigma_y, SF):
    """Cylinder wall thickness t1 [m] for which sigma_vM = sigma_y / SF."""
    return np.sqrt(3) / 2 * p * R * SF / sigma_y


# ---- Example ----
p = 5e5     # internal pressure [Pa]
R = 0.4685         # radius [m]
sigma_y = 503e6 # yield strength, Al 7075-T6 [Pa]
SF = 1.5        # safety factor [-]

t1 = thickness_von_mises(p, R, sigma_y, SF)
print(f"t1           = {t1*1e3:.3f} mm")
print(f"sigma_vM     = {von_mises_stress(p, R, t1)/1e6:.1f} MPa")
print(f"sigma_allow  = {sigma_y/SF/1e6:.1f} MPa")