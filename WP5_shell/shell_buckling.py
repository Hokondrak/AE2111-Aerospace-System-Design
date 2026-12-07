from math import pi, exp, sqrt
from euler_buckling import *


def Q_calculator(p, E, R, t1):
    return (p / E) * (R**2 / t1**2)


def min_lambda_calculator(R, t1, L, v):
    return sqrt((12 / pi**4) * (L**4 / (R**2 * t1**2)) * (1 - v**2))


def k_calculator(lmbd, L, R, t1, v):
    return lmbd + (12 / pi**4) * (L**4 / (R**2 * t1**2)) * (1 - v**2) * (1 / lmbd)


def sigma_cr_shell_buckling_calculator(Q, E, v, k, t1, L):
    return (1.983 - 0.983 * exp(-23.14 * Q)) * k * (pi**2 * E / (12 * (1 - v**2))) * (t1**2 / L**2)


def shell_buckling_check(L, R, t, area, E, v, SF, F_applied_compressible, p=1):
    lmbd = min_lambda_calculator(R, t, L, v)
    k = k_calculator(lmbd, L, R, t, v)
    Q = Q_calculator(p, E, R, t)

    compressive_stress = applied_compressive_stress(F_applied_compressible, SF, area)
    sigma_cr = sigma_cr_shell_buckling_calculator(Q, E, v, k, t, L)

    return compressive_stress <= sigma_cr