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