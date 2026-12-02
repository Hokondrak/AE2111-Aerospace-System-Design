import numpy as np
import matplotlib.pyplot as plt
# from .pull_push_through_analysis_4_8 import *


# This function takes the calculated pull through shear tau_pt as input and a safety_factor with values between a and b as input
# The output is the tau allowable
def tau_allowable(tau_pt, safety_factor):
    return tau_pt / safety_factor


# This function is the simplified derived version of equation 4.8 from the reader of WP4 .
# It returns the pull through shear load (simplified)
def simplified_tau_pt(yield_shear_stress):
    return yield_shear_stress / (3**0.5)


def A_shear_backplate(D_fi_backplate, thickness_backplate):
    return np.pi * D_fi_backplate * thickness_backplate


def A_shear_spacecraft_wall(D_fi_spacecraft_wall, thickness_spacecraft_wall):
    return np.pi * D_fi_spacecraft_wall * thickness_spacecraft_wall


def tau_backplate(F_pt_backplate, A_shear_backplate):
    return F_pt_backplate / A_shear_backplate


def tau_spacecraft_wall(F_pt_sc_wall, A_shear_spacecraft_wall):
    return F_pt_sc_wall / A_shear_spacecraft_wall


# input: [[fastener_index, F_yi_total, F_pi, F_p_Mz_i], ...]
def whatIsAbsMaxF_yi(finalList):
    max = 0
    for i in range(len(finalList)):
        temp = ((finalList[i][1]) ** 2) ** 0.5
        if temp >= max:
            max = temp
    return max


def marginOfSafety(tau_allowable, tau_pt):
    return tau_allowable / tau_pt - 1


# Returns a list like the following:
# [[tau_pt_force, tau_allowable_material, isAllowable]]
# input: [D_fi, thickness, F_pt_max, safety_factor, yield_shear_stress]
def is_tau_allowable(inputList):
    D_fi = inputList[0]
    thickness = inputList[1]
    F_pt_max = inputList[2]
    safety_factor = inputList[3]
    yield_shear_stress = inputList[4]

    isAllowable = False
    A_shear = np.pi * D_fi * thickness
    tau_pt_force = F_pt_max / A_shear
    tau_pt_material = yield_shear_stress / (3**0.5)
    tau_allowable_material = tau_pt_material / safety_factor
    if tau_allowable_material < tau_pt_force:
        isAllowable = False
    else:
        isAllowable = True
    return [[tau_pt_force, tau_allowable_material, isAllowable]]


def toString(is_tau_allowable_list):
    outputString = f"tau pull through load: {is_tau_allowable_list[0][0]} --- allowable material tau: {is_tau_allowable_list[0][1]} --- is Allowable?: {is_tau_allowable_list[0][2]}\n"
    return outputString


def minimal_thickness(
    F_pt_max, safety_factor, tension_yield_stress, inner_diameter_of_fastener
):
    tau_yield_of_material = tension_yield_stress / (3**0.5)
    return (
        F_pt_max
        * safety_factor
        / (tau_yield_of_material * np.pi * inner_diameter_of_fastener)
    )


def minimal_thickness_relation(D_inner, safety_factor, Y):
    tau_yield_of_material = Y / (3**0.5)
    return (
        (22.22 + 117.85 / (69 * 10 ** (-3) - 2 * 2 * 1.5 * D_inner))
        * (3**0.5)
        * safety_factor
        / (np.pi * D_inner * Y)
    )


# D_inner = 1 * 10 ** (-3)
# while D_inner <= 10 * 10 ** (-3):
#     print(
#         f"D_inner [mm] ({D_inner * 10**3}), Thickness [mm] : {minimal_thickness_relation(D_inner, 1.4, 530 * 10**6) * 10**3}\n"
#     )
#     D_inner = D_inner + (0.1 * 10 ** (-3))


# def plot_minimal_thickness_relation(safety_factor, Y):
#     tau_yield_of_material = Y / (3**0.5)
#     x = np.linspace(0.1 / 1000, 10 / 1000, 1000000)
#     D_inner_m = x
#     y = (
#         (22.22 + (117.85 / (69 * 10 ** (-3) - 2 * 2 * 1.5 * D_inner_m)))
#         * (3**0.5)
#         * safety_factor
#         / (np.pi * D_inner_m * Y)
#     )
#     minimum = np.min(y)
#     plt.plot(D_inner_m * 1000, y * 1000)
#     plt.ylabel("Thickness [mm]")
#     plt.xlabel("D_inner [mm]")
#     plt.grid(True)
#     print(f"Minimum Thickness [mm]: {minimum * 1000}\n")
#     plt.show()
#
#
# plot_minimal_thickness_relation(1.4, 530 * 10**6)


import matplotlib.colors as mcolors


def plot_thickness_diameter_feasibility(
    safety_factor, Y, D_inner_mm=None, thickness_mm=None
):

    if D_inner_mm is None:
        D_inner_mm = np.linspace(0.1, 6, 25)

    if thickness_mm is None:
        thickness_mm = np.linspace(0.1, 10, 25)

    D_grid, t_grid = np.meshgrid(D_inner_mm, thickness_mm)

    # Calculate Margin of Safety using your original equation
    MS_grid = (
        t_grid
        / 1000
        / (
            (22.22 + (117.85 / (69 * 10 ** (-3) - 6 * D_grid / 1000)))
            * (3**0.5)
            * safety_factor
            / (np.pi * D_grid / 1000 * Y)
        )
        - 1
    )

    works_grid = MS_grid >= 0

    fig, ax = plt.subplots(figsize=(9, 6))

    cmap = mcolors.ListedColormap(["#e74c3c", "#2ecc71"])

    ax.pcolormesh(
        D_grid,
        t_grid,
        works_grid.astype(int),
        cmap=cmap,
        vmin=0,
        vmax=1,
        shading="nearest",
        edgecolors="white",
        linewidth=1.5,
        alpha=0.85,
    )

    # Annotate each cell with its MS value
    for i in range(len(thickness_mm)):
        for j in range(len(D_inner_mm)):
            ax.text(
                D_inner_mm[j],
                thickness_mm[i],
                f"{MS_grid[i, j]:.2f}",
                ha="center",
                va="center",
                color="black",
                fontsize=8,
                fontweight="bold",
            )

    # Plot analytical critical thickness curve using original equation
    D_fine = np.linspace(D_inner_mm[0], D_inner_mm[-1], 500)

    t_crit = (
        (22.22 + (117.85 / (69 * 10 ** (-3) - 6 * D_fine / 1000)))
        * (3**0.5)
        * safety_factor
        / (np.pi * D_fine / 1000 * Y)
    )

    ax.plot(
        D_fine,
        t_crit * 1000,
        color="black",
        linestyle="--",
        linewidth=2,
        label="Critical Thickness (MS = 0)",
    )

    # Axis formatting
    ax.set_xticks(D_inner_mm)
    ax.set_yticks(thickness_mm)

    step_t = thickness_mm[1] - thickness_mm[0] if len(thickness_mm) > 1 else 0.05

    ax.set_ylim(
        thickness_mm[0] - step_t / 2,
        thickness_mm[-1] + step_t / 2,
    )

    ax.set_xlabel("Inner Diameter $D_{inner}$ [mm]", fontsize=12)
    ax.set_ylabel("Thickness [mm]", fontsize=12)

    ax.set_title(
        f"Thickness-Diameter Feasibility for SF = {safety_factor} (Values = MS)",
        fontsize=13,
    )

    # Legend
    legend_handles = [
        plt.Rectangle(
            (0, 0),
            1,
            1,
            color="#2ecc71",
            alpha=0.85,
            label="Pass (MS ≥ 0)",
        ),
        plt.Rectangle(
            (0, 0),
            1,
            1,
            color="#e74c3c",
            alpha=0.85,
            label="Fail (MS < 0)",
        ),
        plt.Line2D(
            [0],
            [0],
            color="black",
            linestyle="--",
            linewidth=2,
            label="Critical Thickness (MS = 0)",
        ),
    ]

    ax.legend(handles=legend_handles, loc="upper right")

    plt.tight_layout()
    plt.show()

    return MS_grid, works_grid


# def plot_relation(safety_factor, Y):
#     tau_allowable = 530 * 10**6 / (3**0.5 * safety_factor)
#     tau_yield_of_material = Y / (3**0.5)
#     x = np.linspace(0.1 / 1000, 10 / 1000, 1000000)
#     y = np.linspace(0.1 / 1000, 10 / 1000, 1000000)
#     thickness = y
#     D_inner_m = x
#     z = (tau_allowable * np.pi * D_inner_m * thickness) / (
#         22.22 + 117.85 / (69 / 1000 - 6 * D_inner_m)
#     ) - 1
#     minimum = np.min(z)
#     plt.plot(D_inner_m * 1000, thickness * 1000, z * 1000)
#     plt.ylabel("Thickness [mm]")
#     plt.xlabel("D_inner [mm]")
#     plt.grid(True)
#     print(f"Minimum Thickness [mm]: {minimum * 1000}\n")
#     plt.show()
def plot_relation(safety_factor, Y):

    tau_allowable = Y / (np.sqrt(3) * safety_factor)

    # Define ranges
    D_inner_m = np.linspace(0.1 / 1000, 10 / 1000, 200)
    thickness = np.linspace(0.1 / 1000, 10 / 1000, 200)

    # Create 2D coordinate grids
    X, T = np.meshgrid(D_inner_m, thickness)

    # Calculate z for every combination of diameter and thickness
    Z = ((tau_allowable * np.pi * X * T) / (22.22 + 117.85 / (69e-3 - 6 * X))) - 1

    # Find minimum
    min_index = np.unravel_index(np.argmin(Z), Z.shape)

    min_z = Z[min_index]
    min_D = X[min_index]
    min_T = T[min_index]

    # Create 3D plot
    fig = plt.figure(figsize=(10, 7))
    ax = fig.add_subplot(111, projection="3d")

    surface = ax.plot_surface(X * 1000, T * 1000, Z, cmap="viridis", edgecolor="none")

    # Add minimum point
    ax.scatter(min_D * 1000, min_T * 1000, min_z, color="red", s=60, label="Minimum")

    ax.set_xlabel("D_inner [mm]")
    ax.set_ylabel("Thickness [mm]")
    ax.set_zlabel("Z")
    ax.set_title("3D Relation between Diameter, Thickness and Z")

    fig.colorbar(surface, ax=ax, label="Z")
    ax.legend()

    print(f"Minimum Z: {min_z}")
    print(f"Diameter at minimum [mm]: {min_D * 1000}")
    print(f"Thickness at minimum [mm]: {min_T * 1000}")

    plt.show()


plot_relation(1.4, 530 * 10**6)
# input: [D_fi, thickness, F_pt_max, safety_factor, yield_shear_stress]
# input = [2 * 10 ** (-3), 4 * 10 ** (-3), 11807.22, 1.4, 530 * 10**6]
# print(toString(is_tau_allowable(input)))
# print(f"Thickness [mm]: {minimal_thickness(5.634124762 * 10**3, 1.4, 530 * 10**6, 0.5 * 10 ** (-3)) * 10**3}\n")

plot_thickness_diameter_feasibility(1.4, 530 * 10**6, None, None)

