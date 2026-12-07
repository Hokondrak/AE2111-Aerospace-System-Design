import math
import itertools
import numpy as np
import matplotlib.pyplot as plt
from eulerbuckling import *
from shell_buckling import *


def cylinder_mass(rho, L, R, t):
    return cylinder_cross_sectional_area(R, t) * L * rho

def check_criteria(L, R, t):#this function returns True if every criteria / requirement / failure mode is passed and False if not
    I = cylinder_I(R, t)
    area = cylinder_cross_sectional_area(R, t)
    
    #euler buckling:
    sigma_CR_euler_buckling = critical_euler_buckling_stress(E, I, area, L)
    compressive_stress = applied_compressive_stress(F_applied_compressible, SF, area)

    if compressive_stress > sigma_CR_euler_buckling:
        return False

    #pressure stuff:
    

    #shell buckling
    p = 1 #pressure difference
    lmbd = min_lambda_calculator(R, t, L, v) #(shell's slenderness ratio?)
    k = k_calculator(lmbd, L, R, t, v) #shell's buckling coefficient
    Q = Q_calculator(p, E, R, t) #shell's buckling parameter

    if compressive_stress > sigma_cr_shell_buckling_calculator(Q, E, v, k, t, L):
        return False

    return True #passed everything


def evaluate_design_space(rho, L_vals, R_vals, t_vals):
    valid_points = []    # Stores (L, R, t, mass)
    invalid_points = []  # Stores (L, R, t)

    # Evaluate every combination in the 3D grid
    for L, R, t in itertools.product(L_vals, R_vals, t_vals):
        if check_criteria(L, R, t):
            m = cylinder_mass(rho, L, R, t)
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



    


if __name__ == "__main__":
    # Material density [kg/m^3] (e.g., aluminum ~2700)
    rho = 2700.0    #Al2219-T87 : 2.855 * 10^3 kg/m^3 , Ti-6Al-4V : 4.43 * 10^3 kg/m^3
    E = 250 * 10**6 #Al2219-T87 : 73.85 * 10^9 Pa , Ti-6Al-4V : 114.5 * 10^9 Pa
    v= 0.5 #Al2219-T87 : 0.3365 , TI-6AL-4V : 0.34
    F_applied_compressible = 200
    SF = 1.5

    # Define design variable ranges (adjust bounds and resolution as needed)
    L_range = np.linspace(0.5, 2.0, 15)
    R_range = np.linspace(0.05, 0.3, 15)
    t_range = np.linspace(0.001, 0.02, 15)

    valid, invalid, best = evaluate_design_space(rho, L_range, R_range, t_range)

    if best is not None:
        print(f"Minimum Mass Configuration Found:")
        print(f"  L    = {best[0]:.4f} m")
        print(f"  R    = {best[1]:.4f} m")
        print(f"  t    = {best[2]:.5f} m")
        print(f"  Mass = {best[3]:.4f} kg")
    else:
        print("No combinations passed all 3 checks.")

    plot_design_space(valid, invalid, best)