import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np

from lug import thermal_stress_hot

N_F_DEFAULT = 4


def _resolve_asm(d_m, A_sm=None):
    """Returns fastener tensile stress area A_sm [m^2] matching lug.py scaling."""
    d_arr = np.asarray(d_m, dtype=float)
    if A_sm is None:
        return 2.07e-6 * (d_arr / 2.0e-3) ** 2
    return np.asarray(A_sm, dtype=float)


def thermal_force_hot(t_m, d_m, A_sm=None, thermal_kwargs=None):
    """Converts thermal_stress_hot [Pa] into thermal force [N] for thickness t_m and diameter d_m [m]."""
    kw = {} if thermal_kwargs is None else dict(thermal_kwargs)
    sigma_hot = thermal_stress_hot(t_m, d_m, A_sm=A_sm, **kw)
    a_sm_val = _resolve_asm(d_m, A_sm=A_sm)
    return sigma_hot * a_sm_val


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


def minimal_thickness_relation(
    D_inner,
    safety_factor,
    Y,
    thickness=None,
    n_f=N_F_DEFAULT,
    A_sm=None,
    thermal_kwargs=None,
):
    """Computes required thickness [m] using thermal force from thermal_stress_hot.

    Note: thermal_stress_hot depends on both thickness t and diameter d. If `thickness` [m]
    is not provided, `D_inner` [m] is used as a fallback thickness estimate.
    """
    t_eval = D_inner if thickness is None else thickness
    f_th = thermal_force_hot(t_eval, D_inner, A_sm=A_sm, thermal_kwargs=thermal_kwargs)
    net_force = 22.22 - (f_th / n_f) - (117.85 / (69 * 10 ** (-3) - 6 * D_inner))
    return abs(
        net_force
        * (3**0.5)
        * safety_factor
        / (np.pi * D_inner * Y)
    )


def compute_pull_push_feasibility(
    D_inner_mm,
    thickness_mm,
    safety_factor=1.4,
    Y=530 * 10**6,
    n_f=N_F_DEFAULT,
    A_sm=None,
    thermal_kwargs=None,
):
    """Computes Margin of Safety grid and boolean pass/fail mask for pull/push-through."""
    D_grid, t_grid = np.meshgrid(D_inner_mm, thickness_mm)
    D_m = D_grid / 1000.0
    t_m = t_grid / 1000.0
    denom = 69 * 10 ** (-3) - 6 * D_m

    f_th = thermal_force_hot(t_m, D_m, A_sm=A_sm, thermal_kwargs=thermal_kwargs)
    net_force = (22.22 - (f_th / n_f)) - (117.85 / denom)

    with np.errstate(divide="ignore", invalid="ignore"):
        t_req_m = abs(
            net_force
            * (3**0.5)
            * safety_factor
            / (np.pi * D_m * Y)
        )
        MS_grid = t_m / t_req_m - 1

    # Valid only where geometric denominator > 0 (D < 11.5 mm) and MS >= 0
    works_grid = (denom > 0) & (MS_grid >= 0)
    MS_grid = np.where(denom > 0, MS_grid, -1.0)
    return MS_grid, works_grid


def plot_thickness_diameter_feasibility(
    safety_factor,
    Y,
    D_inner_mm=None,
    thickness_mm=None,
    n_f=N_F_DEFAULT,
    A_sm=None,
    thermal_kwargs=None,
):
    if D_inner_mm is None:
        D_inner_mm = np.linspace(0.1, 6, 25)

    if thickness_mm is None:
        thickness_mm = np.linspace(0.1, 10, 25)

    D_grid, t_grid = np.meshgrid(D_inner_mm, thickness_mm)
    MS_grid, works_grid = compute_pull_push_feasibility(
        D_inner_mm,
        thickness_mm,
        safety_factor=safety_factor,
        Y=Y,
        n_f=n_f,
        A_sm=A_sm,
        thermal_kwargs=thermal_kwargs,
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

    D_fine = np.linspace(D_inner_mm[0], min(D_inner_mm[-1], 11.4), 500)
    D_fine_m = D_fine / 1000.0
    t_crit = minimal_thickness_relation(
        D_fine_m,
        safety_factor=safety_factor,
        Y=Y,
        n_f=n_f,
        A_sm=A_sm,
        thermal_kwargs=thermal_kwargs,
    )

    ax.plot(
        D_fine,
        t_crit * 1000,
        color="black",
        linestyle="--",
        linewidth=2,
        label="Critical Thickness (MS = 0)",
    )

    ax.set_xticks(D_inner_mm)
    ax.set_yticks(thickness_mm)

    step_t = thickness_mm[1] - thickness_mm[0] if len(thickness_mm) > 1 else 0.05
    ax.set_ylim(thickness_mm[0] - step_t / 2, thickness_mm[-1] + step_t / 2)

    ax.set_xlabel("Inner Diameter $D_{inner}$ [mm]", fontsize=12)
    ax.set_ylabel("Thickness [mm]", fontsize=12)
    ax.set_title(
        f"Thickness-Diameter Feasibility for SF = {safety_factor} (Values = MS)",
        fontsize=13,
    )

    legend_handles = [
        plt.Rectangle((0, 0), 1, 1, color="#2ecc71", alpha=0.85, label="Pass (MS ≥ 0)"),
        plt.Rectangle((0, 0), 1, 1, color="#e74c3c", alpha=0.85, label="Fail (MS < 0)"),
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

plot_thickness_diameter_feasibility(
        1.4,
        530 * 10**6,
        None,
        None,
        n_f=4,
        thermal_kwargs={"w_over_d": 3.0},
)