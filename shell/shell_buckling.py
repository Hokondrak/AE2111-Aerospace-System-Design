from math import pi, e, sqrt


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

def sigma_cr_shell_buckling_calculator(Q, E, v, k):
    sigma_cr_shell_buckling = (1.983 - 0.983*e**(-23.14 * Q)) * k * (pi * pi * E / (12*(1-v**2))) * (t1 * t1 / (L*L))

    return(sigma_cr_shell_buckling)



#material constants
v= 0.5 #shell's Poisson ratio
E = 1000000 # shell's young modulus

#constants for shell
t1 = 0.001 #shell wall thickness
L = 1 #shell length
R= 1 #shell radius
p = 1 #pressure difference
lmbd = min_lambda_calculator(R, t1, L, v) #(shell's slenderness ratio?)
k = k_calculator(lmbd, L, R, t1, v) #shell's buckling coefficient
Q = Q_calculator(p, E, R, t1) #shell's buckling parameter

print(sigma_cr_shell_buckling_calculator(Q, E, v, k))
