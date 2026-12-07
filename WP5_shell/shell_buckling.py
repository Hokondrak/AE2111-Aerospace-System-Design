from math import pi, e, sqrt
from WP5_shell.euler_buckling import *

#functions for shell buckling calculations and parameters

def Q_calculator(p, E, R, t1):
    Q = (p/E) * (R ** 2 / t1**2)
    return(Q)

def min_lambda_calculator(R, t1, L, v):
    min_lambda = sqrt((12/pi**4) * (L ** 4 / (R ** 2 * t1 ** 2)) * (1 - v ** 2))
    return(min_lambda)

def k_calculator(lmbd, L, R, t1, v):
    k = lmbd + (12/(pi **4)) * (L ** 4 /(R * R * t1 * t1)) * (1- v ** 2) * (1/lmbd)
    return(k)

def sigma_cr_shell_buckling_calculator(Q, E, v, k, t1, L):
    sigma_cr_shell_buckling = (1.983 - 0.983*e**(-23.14 * Q)) * k * (pi * pi * E / (12*(1-v**2))) * (t1 * t1 / (L*L))

    return(sigma_cr_shell_buckling)

def shell_buckling_check(L, R, t, area, E, v, SF, F_applied_compressible):
    p = 1 #pressure difference
    lmbd = min_lambda_calculator(R, t, L, v) #(shell's slenderness ratio?)
    k = k_calculator(lmbd, L, R, t, v) #shell's buckling coefficient
    Q = Q_calculator(p, E, R, t) #shell's buckling parameter

    compressive_stress = applied_compressive_stress(F_applied_compressible, SF, area)

    if compressive_stress > sigma_cr_shell_buckling_calculator(Q, E, v, k, t, L):
        return False #failed

    return True #passed