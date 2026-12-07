import math
from WP5_eulerbuckling import *

def cylinder_mass(rho, L, R, t):
    return cylinder_cross_sectional_area(R, t) * L * rho


F_applied_compressible = 200
SF = 1.5
def check_criteria(L, R, t, E):#this function returns True if every criteria / requirement / failure mode is passed and False if not
    I = cylinder_I(R, t)
    area = cylinder_cross_sectional_area(R, t)
    
    #euler buckling:
    sigma_CR_euler_buckling = critical_euler_buckling_stress(E, I, area, L)
    compressive_stress = applied_compressive_stress(F_applied_compressible, SF, area)

    if compressive_stress > sigma_CR_euler_buckling:
        return False

    #pressure stuff:
    