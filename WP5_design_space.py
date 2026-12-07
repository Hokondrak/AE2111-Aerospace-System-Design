import math
from WP5_eulerbuckling import *

def cylinder_mass(rho, L, R, t):
    return cylinder_cross_sectional_area(R, t) * L * rho