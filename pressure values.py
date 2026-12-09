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

def thickness_von_mises(p, R, sigma_y, SF):
    """Cylinder wall thickness t1 [m] for which sigma_vM = sigma_y / SF."""
    return np.sqrt(3) / 2 * p * R * SF / sigma_y
def weight(R,l,d,t):
    return d*l*2*math.pi*R*t


# ---- Example ----
l = 3.5      #length [m]
p = 5e5      # internal pressure [Pa]
R = 0.4685         # radius [m]
sigma_y = 393e6 # yield strength, Al 2219-T87 [Pa]
d1 = 2800       # density Al 2219-T87 [kg/m^3]

sigma_y2= 828e6     # yield strength Ti 6Al-4V [Pa]
d2 = 4430       # density [kg/m^3]

SF = 1.5        # safety factor [-]

t1 = thickness_von_mises(p, R, sigma_y, SF)
w1= weight(R,l,d1,t1)

print("===== Cyllinder: Al 2219-T87 =====")
print(f"t1           = {t1*1e3:.3f} mm")
print(f"sigma_vM     = {von_mises_stress(p, R, t1)/1e6:.1f} MPa")
print(f"sigma_allow  = {sigma_y/SF/1e6:.1f} MPa")
print(f"weight       = {w1} kg")

print()

print("===== Cyllinder: Ti 6Al-4V =====")
t2=thickness_von_mises(p,R,sigma_y2,SF)
w2= weight(R,l,d2,t2)
print(f"t2           = {t2*1e3:.3f} mm")
print(f"sigma_vM     = {von_mises_stress(p, R, t2)/1e6:.1f} MPa")
print(f"sigma_allow  = {sigma_y2/SF/1e6:.1f} MPa")
print(f"weight       = {w2} kg")

# =====================================================================
# ADDED: closing caps (hemispherical and flat)
# =====================================================================

# ---- Hemispherical caps ----

def von_mises_cap_hemispherical(p, R, t_cap):
    """
    Von Mises stress [Pa] in a hemispherical cap.
    Both in-plane stresses are equal: sigma_1 = sigma_2 = p*R / (2*t_cap),
    so sigma_vM = sqrt(s^2 - s*s + s^2) = s.
    """
    sigma = p * R / (2 * t_cap)
    return np.sqrt(sigma**2 - sigma * sigma + sigma**2)

def thickness_cap_hemispherical(p, R, sigma_y, SF):
    """Hemispherical cap thickness [m] so that sigma_vM = sigma_y / SF (= t1 / sqrt(3))."""
    return p * R * SF / (2 * sigma_y)

def weight_caps_hemispherical(R, d, t_cap):
    """Weight [kg] of TWO hemispherical caps (= one full sphere shell)."""
    return 2 * (d * 2 * math.pi * R**2 * t_cap)


# ---- Flat caps (circular plate under uniform pressure) ----

def von_mises_cap_flat(p, R, t_cap, nu, edge="simply_supported"):
    """
    Maximum von Mises stress [Pa] in a flat circular cap of radius R.

    edge = "simply_supported": max stress at the centre,
           sigma_r = sigma_t = 3(3+nu) p R^2 / (8 t^2)  -> sigma_vM = sigma_r
    edge = "clamped": max stress at the edge,
           sigma_r = 3 p R^2 / (4 t^2), sigma_t = nu * sigma_r
           -> sigma_vM = sigma_r * sqrt(1 - nu + nu^2)
    """
    if edge == "simply_supported":
        sigma_r = 3 * (3 + nu) * p * R**2 / (8 * t_cap**2)
        sigma_t = sigma_r
    elif edge == "clamped":
        sigma_r = 3 * p * R**2 / (4 * t_cap**2)
        sigma_t = nu * sigma_r
    else:
        raise ValueError("edge must be 'simply_supported' or 'clamped'")
    return np.sqrt(sigma_r**2 - sigma_r * sigma_t + sigma_t**2)

def thickness_cap_flat(p, R, sigma_y, SF, nu, edge="simply_supported"):
    """
    Flat cap thickness [m] so that the max von Mises stress = sigma_y / SF.

    simply supported: t = R * sqrt( 3(3+nu) p SF / (8 sigma_y) )
    clamped:          t = R * sqrt( 3 p SF sqrt(1 - nu + nu^2) / (4 sigma_y) )
    """
    if edge == "simply_supported":
        return R * np.sqrt(3 * (3 + nu) * p * SF / (8 * sigma_y))
    elif edge == "clamped":
        return R * np.sqrt(3 * p * SF * np.sqrt(1 - nu + nu**2) / (4 * sigma_y))
    else:
        raise ValueError("edge must be 'simply_supported' or 'clamped'")

def weight_caps_flat(R, d, t_cap):
    """Weight [kg] of TWO flat circular caps."""
    return 2 * (d * math.pi * R**2 * t_cap)


# ---- Extra inputs for the caps ----
nu1 = 0.33      # Poisson's ratio Al 2219-T87 [-]
nu2 = 0.34      # Poisson's ratio Ti 6Al-4V [-]


# ---- Caps: material 1 (Al 2219-T87) ----
t1_hemi = thickness_cap_hemispherical(p, R, sigma_y, SF)
t1_flat = thickness_cap_flat(p, R, sigma_y, SF, nu1, "simply_supported")
w1_hemi = weight_caps_hemispherical(R, d1, t1_hemi)
w1_flat = weight_caps_flat(R, d1, t1_flat)

print()
print("===== Caps: Al 2219-T87 =====")
print(f"t_cap hemi   = {t1_hemi*1e3:.3f} mm")
print(f"sigma_vM     = {von_mises_cap_hemispherical(p, R, t1_hemi)/1e6:.1f} MPa")
print(f"weight caps  = {w1_hemi:.3f} kg  (both ends)")
print(f"total weight = {w1 + w1_hemi:.3f} kg  (cylinder + hemispherical caps)")
print()
print(f"t_cap flat   = {t1_flat*1e3:.3f} mm")
print(f"sigma_vM     = {von_mises_cap_flat(p, R, t1_flat, nu1, 'simply_supported')/1e6:.1f} MPa")
print(f"weight caps  = {w1_flat:.3f} kg  (both ends)")
print(f"total weight = {w1 + w1_flat:.3f} kg  (cylinder + flat caps)")


# ---- Caps: material 2 (Ti 6Al-4V) ----
t2_hemi = thickness_cap_hemispherical(p, R, sigma_y2, SF)
t2_flat = thickness_cap_flat(p, R, sigma_y2, SF, nu2, "simply_supported")
w2_hemi = weight_caps_hemispherical(R, d2, t2_hemi)
w2_flat = weight_caps_flat(R, d2, t2_flat)

print()
print("===== Caps: Ti 6Al-4V =====")
print(f"t_cap hemi   = {t2_hemi*1e3:.3f} mm")
print(f"sigma_vM     = {von_mises_cap_hemispherical(p, R, t2_hemi)/1e6:.1f} MPa")
print(f"weight caps  = {w2_hemi:.3f} kg  (both ends)")
print(f"total weight = {w2 + w2_hemi:.3f} kg  (cylinder + hemispherical caps)")
print()
print(f"t_cap flat   = {t2_flat*1e3:.3f} mm")
print(f"sigma_vM     = {von_mises_cap_flat(p, R, t2_flat, nu2, 'simply_supported')/1e6:.1f} MPa")
print(f"weight caps  = {w2_flat:.3f} kg  (both ends)")
print(f"total weight = {w2 + w2_flat:.3f} kg  (cylinder + flat caps)")