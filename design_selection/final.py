import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np

from Bearing import compute_bearing_feasibility
from Pull_push import compute_pull_push_feasibility


def plot_combined_feasibility(
    D,
    t2,
    M=1,
    N=2,
    w=34.5,
    sigma_critical=359,
    safety_factor=1.4,
    Y=530 * 10**6,
    enforce_D_max_in_cells=True,
):
    """Combines bearing stress and pull/push-through checks onto a single feasibility grid.

    Green = passes BOTH checks (and D <= D_max if enforce_D_max_in_cells is True).
    Red   = fails at least one check.
    """
    # 1. Run Bearing Check
    bearing_stress_grid, works_bearing, P_i, D_max = compute_bearing_feasibility(
        D, t2, M=M, N=N, w=w, sigma_critical=sigma_critical
    )

    # 2. Run Pull/Push-Through Check
    MS_grid, works_pull_push = compute_pull_push_feasibility(
        D, t2, safety_factor=safety_factor, Y=Y
    )

    # 3. Combine Feasibility Masks
    D_grid, T_grid = np.meshgrid(D, t2)
    works_geom = (D_grid <= D_max) if enforce_D_max_in_cells else np.ones_like(D_grid, dtype=bool)
    combined_works = works_bearing & works_pull_push & works_geom

    # --- Plotting ---
    fig, ax = plt.subplots(figsize=(11, 6.5))
    cmap = mcolors.ListedColormap(['#e74c3c', '#2ecc71'])

    ax.pcolormesh(
        D_grid,
        T_grid,
        combined_works.astype(int),
        cmap=cmap,
        vmin=0,
        vmax=1,
        shading='nearest',
        edgecolors='white',
        linewidth=1.5,
        alpha=0.85,
    )

    # Plot Bearing Critical Thickness Curve (dashed black)
    D_fine = np.linspace(D[0], D[-1], 400)
    t_crit_bearing = P_i / (D_fine * sigma_critical)
    ax.plot(
        D_fine,
        t_crit_bearing,
        color='black',
        linestyle='--',
        linewidth=2,
        label=f'Bearing Limit (< {sigma_critical} MPa)',
    )

    # Plot Pull/Push-Through Critical Thickness Curve (dotted purple/dark-magenta)
    D_fine_pp = D_fine[D_fine < 11.45]  # Avoid asymptote at 69e-3 / 6 = 11.5 mm
    t_crit_pp_mm = (
        (22.22 + (117.85 / (69 * 10**(-3) - 6 * D_fine_pp / 1000)))
        * (3**0.5)
        * safety_factor
        / (np.pi * D_fine_pp / 1000 * Y)
    ) * 1000
    ax.plot(
        D_fine_pp,
        t_crit_pp_mm,
        color='#8e44ad',
        linestyle=':',
        linewidth=2.5,
        label=f'Pull/Push Limit (MS ≥ 0, SF={safety_factor})',
    )

    # Plot Max Diameter Limit Line (dash-dot blue)
    ax.axvline(
        x=D_max,
        color='#2980b9',
        linestyle='-.',
        linewidth=2.5,
        label=f'Max Diameter Limit (D_max = {D_max:.2f} mm)',
    )

    # Axis formatting
    ax.set_xticks(D)
    ax.set_yticks(t2)

    step_d = D[1] - D[0] if len(D) > 1 else 0.1
    step_t = t2[1] - t2[0] if len(t2) > 1 else 0.05

    x_min = min(D[0], D_max) - step_d / 2
    x_max = max(D[-1], D_max) + step_d / 2
    ax.set_xlim(x_min, x_max)
    ax.set_ylim(t2[0] - step_t / 2, t2[-1] + step_t / 2)

    ax.set_xlabel('Fastener Diameter D (mm)', fontsize=12)
    ax.set_ylabel('Thickness t (mm)', fontsize=12)
    ax.set_title(
        f'Combined Bearing & Pull/Push Feasibility (M={M}, N={N}) — Click any cell for details',
        fontsize=13,
    )

    # Interactive click tooltip showing both checks
    annot = ax.annotate(
        '',
        xy=(0, 0),
        xytext=(15, 15),
        textcoords='offset points',
        bbox=dict(boxstyle='round,pad=0.5', fc='white', ec='black', lw=1.5, alpha=0.95),
        arrowprops=dict(arrowstyle='->', color='black', lw=1.5),
        fontsize=8.5,
        fontweight='bold',
        zorder=10,
    )
    annot.set_visible(False)

    def on_click(event):
        if event.inaxes != ax:
            annot.set_visible(False)
            fig.canvas.draw_idle()
            return

        col = int(np.argmin(np.abs(D - event.xdata)))
        row = int(np.argmin(np.abs(t2 - event.ydata)))

        if abs(D[col] - event.xdata) <= step_d / 2 and abs(t2[row] - event.ydata) <= step_t / 2:
            stress_val = bearing_stress_grid[row, col]
            ms_val = MS_grid[row, col]

            pass_b = works_bearing[row, col]
            pass_pp = works_pull_push[row, col]
            pass_g = works_geom[row, col]
            overall = 'PASS (BOTH)' if (pass_b and pass_pp and pass_g) else 'FAIL'

            annot.xy = (D[col], t2[row])
            annot.set_text(
                f'D = {D[col]:.2f} mm | t = {t2[row]:.3f} mm -> {overall}\n'
                f'• Bearing: {stress_val:.1f} / {sigma_critical} MPa ({"OK" if pass_b else "FAIL"})\n'
                f'• Pull/Push MS: {ms_val:.2f} ({"OK" if pass_pp else "FAIL"})\n'
                f'• Geometry (D ≤ {D_max:.2f}): {"OK" if pass_g else "EXCEEDS D_max"}'
            )

            x_offset = -220 if col > len(D) * 0.6 else 15
            y_offset = -65 if row > len(t2) * 0.7 else 15
            annot.set_position((x_offset, y_offset))
            annot.set_visible(True)
        else:
            annot.set_visible(False)

        fig.canvas.draw_idle()

    fig.canvas.mpl_connect('button_press_event', on_click)

    # Legend
    legend_handles = [
        plt.Rectangle((0, 0), 1, 1, color='#2ecc71', alpha=0.85, label='Pass Both Checks'),
        plt.Rectangle((0, 0), 1, 1, color='#e74c3c', alpha=0.85, label='Fail (≥ 1 Check)'),
        plt.Line2D([0], [0], color='black', linestyle='--', linewidth=2, label=f'Bearing Limit (< {sigma_critical} MPa)'),
        plt.Line2D([0], [0], color='#8e44ad', linestyle=':', linewidth=2.5, label=f'Pull/Push Limit (MS ≥ 0)'),
        plt.Line2D([0], [0], color='#2980b9', linestyle='-.', linewidth=2.5, label=f'Max Diameter ({D_max:.2f} mm)'),
    ]
    ax.legend(handles=legend_handles, loc='upper right')

    plt.tight_layout()
    plt.show()


if __name__ == '__main__':
    # --- Shared Parameters (Edit here) ---
    M = 1                  # Number of columns (one side)
    N = 2                  # Number of fasteners per column
    w = 34.5               # Total width [mm]
    sigma_critical = 359   # Bearing yield stress [MPa] (Al7075-T6)
    safety_factor = 1.4    # Pull/push safety factor
    Y = 530 * 10**6        # Tension yield stress [Pa]

    # Common grid spanning relevant diameters and thicknesses for both checks
    D = np.linspace(1.0, 8.0, 15)     # Diameter range [mm]
    t2 = np.linspace(0.05, 10, 50)  # Thickness range [mm]

    plot_combined_feasibility(
        D=D,
        t2=t2,
        M=M,
        N=N,
        w=w,
        sigma_critical=sigma_critical,
        safety_factor=safety_factor,
        Y=Y,
        enforce_D_max_in_cells=True,
    )