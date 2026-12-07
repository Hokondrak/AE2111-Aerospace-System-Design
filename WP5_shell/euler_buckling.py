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

def euler_buckling_check(L, R, t, E, I, area, SF, F_applied_compressible):
    sigma_CR_euler_buckling = critical_euler_buckling_stress(E, I, area, L)
    compressive_stress = applied_compressive_stress(F_applied_compressible, SF, area)

    if compressive_stress > sigma_CR_euler_buckling:
        return False