import math
import itertools
import numpy as np
import matplotlib.pyplot as plt

from euler_buckling import *
from shell_buckling import *
from pressure_calc import *

class Material():
    def __init__(self, rho, E, sigma_yield, poissonratio):
        self.rho = rho
        self.E = E
        self.sigma_yield = sigma_yield
        self.poissonratio = poissonratio

def cylinder_mass(rho, L, R, t):
    return cylinder_cross_sectional_area(R, t) * L * rho

def check_criteria(L, R, t, material):#this function returns True if every criteria / requirement / failure mode is passed and False if not
    I = cylinder_I(R, t)
    area = cylinder_cross_sectional_area(R, t)
    
    #euler buckling:
    if not euler_buckling_check(L, R, t, material.E, I, area, SF, F_applied_compressible):
        return False

    #pressure stuff:
    if not pressure_check(L, R, t, p, material.sigma_yield, SF):
        return False

    #shell buckling
    if not shell_buckling_check(L, R, t, area, material.E, material.poissonratio, SF, F_applied_compressible):
        return False

    #extra check that applied stress < yield stress:
    if applied_compressive_stress(F_applied_compressible, SF, area) > material.sigma_yield:
        return False

    return True #passed everything


def evaluate_design_space(material, L_vals, R_vals, t_vals):
    valid_points = []    # Stores (L, R, t, mass)
    invalid_points = []  # Stores (L, R, t)

    # Evaluate every combination in the 3D grid
    for L, R, t in itertools.product(L_vals, R_vals, t_vals):
        if check_criteria(L, R, t, material):
            m = cylinder_mass(material.rho, L, R, t)
            valid_points.append((L, R, t, m))
        else:
            invalid_points.append((L, R, t))

    valid_points = np.array(valid_points) if valid_points else np.empty((0, 4))
    invalid_points = np.array(invalid_points) if invalid_points else np.empty((0, 3))

    # Find minimum mass configuration among valid (green) points
    min_mass_config = None
    if len(valid_points) > 0:
        min_idx = np.argmin(valid_points[:, 3])
        min_mass_config = valid_points[min_idx]  # [L, R, t, min_mass]

    return valid_points, invalid_points, min_mass_config


def plot_design_space(valid_points, invalid_points, min_mass_config):
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')

    # Plot failing points in red (low alpha prevents outer red points from hiding inner green ones)
    if len(invalid_points) > 0:
        ax.scatter(
            invalid_points[:, 0], invalid_points[:, 1], invalid_points[:, 2],
            c='red', alpha=0.15, s=15, label='Failed Checks'
        )

    # Plot passing points in green
    if len(valid_points) > 0:
        ax.scatter(
            valid_points[:, 0], valid_points[:, 1], valid_points[:, 2],
            c='green', alpha=0.7, s=25, label='Passed All Checks'
        )

    # Highlight minimum mass configuration
    if min_mass_config is not None:
        L_opt, R_opt, t_opt, m_opt = min_mass_config
        ax.scatter(
            [L_opt], [R_opt], [t_opt],
            c='gold', edgecolors='black', marker='*', s=250, zorder=10,
            label=f'Min Mass: {m_opt:.4f} kg\n(L={L_opt:.3f}, R={R_opt:.3f}, t={t_opt:.4f})'
        )

    ax.set_xlabel('Length, L [m]')
    ax.set_ylabel('Radius, R [m]')
    ax.set_zlabel('Thickness, t [m]')
    ax.set_title('3D Design Space Feasibility & Minimum Mass')
    ax.legend(loc='upper right')
    plt.tight_layout()
    plt.show()

def main(material):
    L_min, L_max = 3.15, 10.00
    R_min, R_max = 0.467, 2.5
    t_min, t_max = 0.1, 10

    # Generate grids starting directly at L_min, R_min, and t_min
    n_points = 20
    L_range = np.linspace(L_min, L_max, n_points)
    R_range = np.linspace(R_min, R_max, n_points)
    t_range = np.linspace(t_min, t_max, n_points)
    valid, invalid, best = evaluate_design_space(material, L_range, R_range, t_range)

    if best is not None:
        print(f"Minimum Mass Configuration Found:")
        print(f"  L    = {best[0]:.4f} m")
        print(f"  R    = {best[1]:.4f} m")
        print(f"  t    = {best[2]:.5f} m")
        print(f"  Mass = {best[3]:.4f} kg")
    else:
        print("No combinations passed all 3 checks.")

    plot_design_space(valid, invalid, best)

#if __name__ == "__main__":
aluminum = Material(2840, 72 * 10**9, 331 * 10**6, 0.3365)
titanium = Material(4410, 110 * 10**9, 786 * 10**6, 0.34)

F_applied_compressible = 200000000
SF = 1.5
main(aluminum)