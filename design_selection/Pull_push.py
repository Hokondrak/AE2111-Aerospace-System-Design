import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np

from lug import thermal_force_hot


def tau_allowable(tau_pt, safety_factor):
    return tau_pt / safety_factor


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


def whatIsAbsMaxF_yi(finalList):
    max_val = 0
    for i in range(len(finalList)):
        temp = ((finalList[i][1]) ** 2) ** 0.5
        if temp >= max_val:
            max_val = temp
    return max_val


def marginOfSafety(tau_allowable, tau_pt):
    return tau_allowable / tau_pt - 1


def is_tau_allowable(inputList):
    D_fi = inputList[0]
    thickness = inputList[1]
    F_pt_max = inputList[2]
    safety_factor = inputList[3]
    yield_shear_stress = inputList[4]

    A_shear = np.pi * D_fi * thickness
    tau_pt_force = F_pt_max / A_shear
    tau_pt_material = yield_shear_stress / (3**0.5)
    tau_allowable_material = tau_pt_material / safety_factor
    isAllowable = tau_allowable_material >= tau_pt_force
    return [[tau_pt_force, tau_allowable_material, isAllowable]]


def toString(is_tau_allowable_list):
    return (
        f"tau pull through load: {is_tau_allowable_list[0][0]} --- "
        f"allowable material tau: {is_tau_allowable_list[0][1]} --- "
        f"is Allowable?: {is_tau_allowable_list[0][2]}\n"
    )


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
    return (
        (22.22 + 117.85 / (24 * 10 ** (-3) - 6 * D_inner))
        * (3**0.5)
        * safety_factor
        / (np.pi * D_inner * Y)
    )


def compute_pull_push_feasibility(
    D_inner_mm,
    M,
    N,
    thickness_mm,
    safety_factor=1.4,
    Y=530 * 10**6,
    thermal_kwargs=None,
    W=35.0,
):
    """Computes Margin of Safety grid and boolean pass/fail mask for pull/push-through,
    given M columns (one side) and N fasteners per column, including the hot-case
    out-of-plane thermal force in each fastener.
    """
    if thermal_kwargs is None:
        thermal_kwargs = {}

    D_grid, t_grid = np.meshgrid(D_inner_mm, thickness_mm)
    D_m = D_grid / 1000.0
    t_m = t_grid / 1000.0
    W_m = W / 1000.0

    Mx = 117.85
    e_m = 1.5 * D_m

    sum_z2 = np.zeros_like(D_m)
    z_i = []
    for j in range(1, N + 1):
        z_j = W_m / 2.0 - e_m - (j - 1) / (N - 1) * (W_m - 2.0 * e_m)
        z_i.append(z_j)
        sum_z2 += z_j**2

    # Total sum of z_j^2 across all 2*M columns
    total_sum_z2 = 2.0 * M * sum_z2

    F_direct_per_fastener = 88.88 / (2.0 * M * N)
    F_th_hot = thermal_force_hot(t_m, D_m, **thermal_kwargs)

    F_total_list = []
    for i in range(N):
        F_i_moment = Mx * z_i[i] / total_sum_z2
        F_total_i = -F_i_moment + F_direct_per_fastener - F_th_hot
        F_total_list.append(F_total_i)

    # Governing (maximum magnitude) fastener force across all N positions at each (t, D)
    F_pt_total = np.max(np.abs(np.stack(F_total_list, axis=0)), axis=0)

    # Geometric validity: inner fastener spacing must remain positive (W > 2*e = 3*D)
    geom_valid = (W_m - 2.0 * e_m) > 0

    with np.errstate(divide='ignore', invalid='ignore'):
        t_req_m = (
            F_pt_total
            * (3**0.5)
            * safety_factor
            / (np.pi * D_m * Y)
        )
        MS_grid = t_m / t_req_m - 1

    works_grid = geom_valid & (MS_grid >= 0)
    MS_grid = np.where(geom_valid, MS_grid, -1.0)
    return MS_grid, works_grid


def plot_thickness_diameter_feasibility(
    safety_factor,
    Y,
    D_inner_mm=None,
    thickness_mm=None,
    M=1,
    N=2,
    W=35.0,
):
    if D_inner_mm is None:
        D_inner_mm = np.linspace(0.1, 6, 25)

    if thickness_mm is None:
        thickness_mm = np.linspace(0.1, 10, 25)

    D_grid, t_grid = np.meshgrid(D_inner_mm, thickness_mm)
    MS_grid, works_grid = compute_pull_push_feasibility(
        D_inner_mm, M, N, thickness_mm, safety_factor=safety_factor, Y=Y, W=W
    )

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

    ax.set_xticks(D_inner_mm)
    ax.set_yticks(thickness_mm)

    step_t = thickness_mm[1] - thickness_mm[0] if len(thickness_mm) > 1 else 0.05
    ax.set_ylim(thickness_mm[0] - step_t / 2, thickness_mm[-1] + step_t / 2)

    ax.set_xlabel("Inner Diameter $D_{inner}$ [mm]", fontsize=12)
    ax.set_ylabel("Thickness [mm]", fontsize=12)
    ax.set_title(
        f'Thickness-Diameter Feasibility (M = {M}, N = {N}, SF = {safety_factor})',
        fontsize=13,
    )

    legend_handles = [
        plt.Rectangle((0, 0), 1, 1, color='#2ecc71', alpha=0.85, label='Pass (MS ≥ 0)'),
        plt.Rectangle((0, 0), 1, 1, color='#e74c3c', alpha=0.85, label='Fail (MS < 0)'),
    ]

    ax.legend(handles=legend_handles, loc="upper right")
    plt.tight_layout()
    plt.show()

    return MS_grid, works_grid


if __name__ == '__main__':
    plot_thickness_diameter_feasibility(1.4, 530 * 10**6, None, None, M=1, N=2, W=35.0)
