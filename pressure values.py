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
print(f"t1           = {t1*1e3:.3f} mm")
print(f"sigma_vM     = {von_mises_stress(p, R, t1)/1e6:.1f} MPa")
print(f"sigma_allow  = {sigma_y/SF/1e6:.1f} MPa")
print(f"weight       = {w1} kg")

print()

t2=thickness_von_mises(p,R,sigma_y2,SF)
w2= weight(R,l,d2,t2)
print(f"t2           = {t2*1e3:.3f} mm")
print(f"sigma_vM     = {von_mises_stress(p, R, t2)/1e6:.1f} MPa")
print(f"sigma_allow  = {sigma_y2/SF/1e6:.1f} MPa")
print(f"weight       = {w2} kg")