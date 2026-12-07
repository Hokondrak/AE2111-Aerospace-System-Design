import math

def critical_euler_buckling_stress(E, I, A, L):
    return math.pi**2 * E * I / (A * L**2)

def applied_compressive_stress(Fmax, safety_factor, cross_sectional_area):
    return Fmax * safety_factor / cross_sectional_area

def cylinder_I(R, t):
    return math.pi * R**3 * t

def cylinder_cross_sectional_area(R, t):
    return 2*math.pi*R*t

def cylinder_mass(rho, L, R, t):
    return cylinder_cross_sectional_area(R, t) * L * rho