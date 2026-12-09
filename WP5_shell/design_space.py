import itertools
from dataclasses import dataclass
import numpy as np
import matplotlib.pyplot as plt

from euler_buckling import *
from shell_buckling import *
from pressure_calc import *


@dataclass
class Material:
    name: str
    rho: float          # Density [kg/m^3]
    E: float            # Young's modulus [Pa]
    sigma_yield: float  # Yield strength [Pa]
    poissonratio: float # Poisson's ratio [-]


def cylinder_mass(rho, L, R, t):
    return cylinder_cross_sectional_area(R, t) * L * rho


def check_criteria(L, R, t, material, p, F_comp, SF):
    """Returns True if every requirement / failure mode passes."""
    # Guard against physically impossible wall thickness (t >= R)
    if t >= R or t <= 0 or R <= 0 or L <= 0:
        return False

    I = cylinder_I(R, t, is_thinwalled)
    area = cylinder_cross_sectional_area(R, t, is_thinwalled)

    # 1. Euler buckling
    if not euler_buckling_check(L, R, t, material.E, I, area, SF, F_comp):
        return False

    # 2. Internal pressure
    if not pressure_check(L, R, t, p, material.sigma_yield, SF):
        return False

    # 3. Shell buckling
    if not shell_buckling_check(L, R, t, area, material.E, material.poissonratio, SF, F_comp):
        return False

    # 4. Pure compressive yield check
    if applied_compressive_stress(F_comp, SF, area) > material.sigma_yield:
        return False

    # 5. thin walled check
    if t > R/10:
        return False

    return True


def evaluate_design_space(material, L_vals, R_vals, t_vals, p, F_comp, SF):
    valid_points = []    # Stores (L, R, t, mass)
    invalid_points = []  # Stores (L, R, t)

    for L, R, t in itertools.product(L_vals, R_vals, t_vals):
        if check_criteria(L, R, t, material, p, F_comp, SF):
            m = cylinder_mass(material.rho, L, R, t)
            valid_points.append((L, R, t, m))
        else:
            invalid_points.append((L, R, t))

    valid_points = np.array(valid_points) if valid_points else np.empty((0, 4))
    invalid_points = np.array(invalid_points) if invalid_points else np.empty((0, 3))

    min_mass_config = None
    if len(valid_points) > 0:
        min_idx = np.argmin(valid_points[:, 3])
        min_mass_config = valid_points[min_idx]  # [L, R, t, min_mass]

    return valid_points, invalid_points, min_mass_config


def plot_design_space(material, valid_points, invalid_points, min_mass_config, bounds):
    (L_min, L_max), (R_min, R_max), (t_min, t_max) = bounds

    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')

    if len(invalid_points) > 0:
        ax.scatter(
            invalid_points[:, 0], invalid_points[:, 1], invalid_points[:, 2],
            c='crimson', alpha=0.35, s=18, depthshade=False, label='Failed Checks'
        )

    if len(valid_points) > 0:
        ax.scatter(
            valid_points[:, 0], valid_points[:, 1], valid_points[:, 2],
            c='limegreen', edgecolors='darkgreen', linewidths=0.5,
            alpha=0.95, s=35, depthshade=False, label='Passed All Checks'
        )

    if min_mass_config is not None:
        L_opt, R_opt, t_opt, m_opt = min_mass_config
        ax.scatter(
            [L_opt], [R_opt], [t_opt],
            c='gold', edgecolors='black', marker='*', s=300, zorder=10,
            label=f'Min Mass: {m_opt:.2f} kg\n(L={L_opt:.3f}, R={R_opt:.3f}, t={t_opt:.4f})'
        )

    ax.set_xlim(L_min, L_max)
    ax.set_ylim(R_min, R_max)
    ax.set_zlim(t_min, t_max)

    ax.set_xlabel('Length, L [m]')
    ax.set_ylabel('Radius, R [m]')
    ax.set_zlabel('Thickness, t [m]')
    ax.set_title(f'3D Design Space — {material.name}')
    ax.legend(loc='upper right')
    plt.tight_layout()
    plt.show()


def run_comparison(materials, p, F_comp, SF):
    # Design bounds (keep t_max < R_min or rely on the t >= R guard inside check_criteria)
    L_min, L_max = 3.15, 100.00
    R_min, R_max = 0.001, 2.7 #0.467, 2.50
    t_min, t_max = 0.0001, 0.45

    bounds = ((L_min, L_max), (R_min, R_max), (t_min, t_max))

    n_points = 20
    L_range = np.linspace(L_min, L_max, n_points)
    R_range = np.linspace(R_min, R_max, n_points)
    t_range = np.linspace(t_min, t_max, n_points)

    for mat in materials:
        valid, invalid, best = evaluate_design_space(
            mat, L_range, R_range, t_range, p, F_comp, SF
        )

        print(f"===== {mat.name} =====")
        if best is not None:
            print(f"  L    = {best[0]:.4f} m")
            print(f"  R    = {best[1]:.4f} m")
            print(f"  t    = {best[2]:.5f} m")
            print(f"  Mass = {best[3]:.2f} kg\n")
        else:
            print("  No combinations passed all checks.\n")

        plot_design_space(mat, valid, invalid, best, bounds)


if __name__ == "__main__":
    materials = [
        Material("Aluminum 2219-T87", 2840, 72e9, 331e6, 0.3365),
        Material("Titanium 6Al-4V", 4410, 110e9, 786e6, 0.34),
        Material("Carbon fiber", 1930, 100e9, 500e6, 0.27)
        #Material("polycarbonate (plastic)")
    ]

    p_internal = 5e5            # Internal pressure [Pa]
    F_applied_compressible = 6*9.81*2282 # Compressive load [N]
    SF = 1.5                    # Safety factor [-]
    is_thinwalled = False

    run_comparison(materials, p_internal, F_applied_compressible, SF)