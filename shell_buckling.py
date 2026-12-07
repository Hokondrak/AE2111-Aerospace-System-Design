

#material constants
v= 0 #shell's Poisson ratio
E = 0 # shell's young modulus

#constants for shell
t1 = 0 #shell wall thickness
L = 0 #shell length
R= 0 #shell radiuss
p = 0 #pressure difference

#calculation pressure parameter Q

def Q_calculator(p, E, R, t1):
    Q = (p/E) * (R ** 2 / t1**2)

    return(Q)


