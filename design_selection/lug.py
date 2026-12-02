import numpy as np


def _compute_thermal_force(
    t,
    d,
    J_s,
    J_a,
    J_ir,
    w_over_d=3.0,
    w=None,
    e=None,
    alpha_absorb=0.15,
    epsilon_ir=0.05,
    alpha_c=23.4e-6,
    alpha_b=13.0e-6,
    E_b=200e9,
    phi=0.32,
    T_ref=15 + 273.15,
    power=0.0,
    A_sm=2.07e-6,
    scale_A_sm_with_d=False,
):
    """Computes thermally induced fastener force F_deltaT [N] for given (t, d) [m].

    If w or e are omitted, defaults to round-ended lug geometry:
    w = w_over_d * d and e = w / 2.
    By default uses A_sm = 2.07e-6 m^2; set scale_A_sm_with_d=True to scale A_sm
    proportionally to (d / 2e-3)**2.
    """
    t_arr = np.asarray(t, dtype=float)
    d_arr = np.asarray(d, dtype=float)

    w_val = (w_over_d * d_arr) if w is None else np.asarray(w, dtype=float)
    e_val = (w_val / 2.0) if e is None else np.asarray(e, dtype=float)

    if scale_A_sm_with_d:
        A_sm_val = A_sm * (d_arr / 2.0e-3) ** 2
    else:
        A_sm_val = np.asarray(A_sm, dtype=float)

    A_i = (
        e_val * w_val
        + 0.5 * (w_val * 0.5) ** 2 * np.pi
        + np.pi * (w_val * 0.5) * t_arr * 0.5
        - (d_arr / 2.0) ** 2 * np.pi
    )
    A_e = (
        e_val * w_val * 2.0
        + 0.5 * (w_val * 0.5) ** 2 * np.pi * 2.0
        + np.pi * (w_val * 0.5) * t_arr
        - (d_arr / 2.0) ** 2 * np.pi * 2.0
        + w_val * t_arr
    )

    sigma_sb = 5.67e-8
    T_eq = (
        (alpha_absorb * J_s * A_i + alpha_absorb * J_a * A_i + epsilon_ir * J_ir * A_i + power)
        / (epsilon_ir * sigma_sb * A_e)
    ) ** 0.25

    delta_T = T_eq - T_ref
    F_deltaT = (alpha_c - alpha_b) * delta_T * E_b * A_sm_val * (1.0 - phi)

    return F_deltaT


def thermal_force_hot(t, d, w_over_d=3.0, w=None, e=None, **kwargs):
    """Returns thermally induced fastener force F_deltaT [N] for the HOT case at thickness t [m] and diameter d [m]."""
    return _compute_thermal_force(
        t=t, d=d, J_s=14000.0, J_a=740.0, J_ir=7960.0, w_over_d=w_over_d, w=w, e=e, **kwargs
    )


def thermal_force_cold(t, d, w_over_d=3.0, w=None, e=None, **kwargs):
    """Returns thermally induced fastener force F_deltaT [N] for the COLD case at thickness t [m] and diameter d [m]."""
    return _compute_thermal_force(
        t=t, d=d, J_s=0.0, J_a=0.0, J_ir=3.0, w_over_d=w_over_d, w=w, e=e, **kwargs
    )


if __name__ == '__main__':
    d_vals = np.linspace(2e-3, 10e-3, 5)
    t_vals = np.linspace(1e-3, 5e-3, 5)
    D_grid, T_grid = np.meshgrid(d_vals, t_vals)

    print("Hot case thermal force [N]:\n", np.round(thermal_force_hot(T_grid, D_grid), 2))
    print("\nCold case thermal force [N]:\n", np.round(thermal_force_cold(T_grid, D_grid), 2))