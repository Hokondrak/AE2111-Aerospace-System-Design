import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import math

from Bearing import compute_bearing_feasibility
from Pull_push import compute_pull_push_feasibility


def plot_combined_feasibility_grid(
    D,
    t2,
    N_values=(2, 3, 4, 5),
    M=1,
    w=35,
    sigma_critical=359,
    safety_factor=1.4,
    Y=530 * 10**6,
    enforce_D_max_in_cells=True,
):
    """Plots a 2x2 grid of combined bearing and pull/push-through feasibility charts
    for each value in N_values (default N = 2, 3, 4, 5), passing M and N to both checks.
    """
    n_plots = len(N_values)
    ncols = 2
    nrows = int(np.ceil(n_plots / ncols))

    fig, axes = plt.subplots(
        nrows, ncols, figsize=(15, 5.5 * nrows), sharex=True, sharey=True
    )
    axes_flat = np.atleast_1d(axes).ravel()
    cmap = mcolors.ListedColormap(['#e74c3c', '#2ecc71'])

    D_grid, T_grid = np.meshgrid(D, t2)

    step_d = D[1] - D[0] if len(D) > 1 else 0.1
    step_t = t2[1] - t2[0] if len(t2) > 1 else 0.05

    subplot_states = []

    for idx, N in enumerate(N_values):
        ax = axes_flat[idx]
        number_fasteners = 2 * M * N

        # 1. Run Bearing Check for this (M, N)
        bearing_stress_grid, works_bearing, _, D_max = compute_bearing_feasibility(
            D,
            t2,
            number_fasteners=number_fasteners,
            M=M,
            N=N,
            w=w,
            sigma_critical=sigma_critical,
        )

        # 2. Run Pull/Push-Through Check for this (M, N)
        MS_grid, works_pull_push = compute_pull_push_feasibility(
            D,
            M,
            N,
            t2,
            safety_factor=safety_factor,
            Y=Y,
            W=w,
        )

        # 3. Combine Feasibility Masks
        works_geom = (
            (D_grid <= D_max)
            if enforce_D_max_in_cells
            else np.ones_like(D_grid, dtype=bool)
        )
        combined_works = works_bearing & works_pull_push & works_geom

        # 4. Plot Discrete Feasibility Grid
        ax.pcolormesh(
            D_grid,
            T_grid,
            combined_works.astype(int),
            cmap=cmap,
            vmin=0,
            vmax=1,
            shading='nearest',
            edgecolors='white',
            linewidth=1.0,
            alpha=0.85,
        )

        # 5. Plot Bearing Critical Contour (bearing_stress == sigma_critical)
        ax.contour(
            D_grid,
            T_grid,
            bearing_stress_grid,
            levels=[sigma_critical],
            colors='black',
            linestyles='--',
            linewidths=1.8,
        )

        # 6. Plot Pull/Push-Through Critical Contour (MS == 0)
        ax.contour(
            D_grid,
            T_grid,
            MS_grid,
            levels=[0.0],
            colors='#8e44ad',
            linestyles=':',
            linewidths=2.2,
        )

        # 7. Plot Max Diameter Limit Line (dash-dot blue)
        ax.axvline(
            x=D_max,
            color='#2980b9',
            linestyle='-.',
            linewidth=2.2,
        )

        # Formatting
        ax.set_xticks(D)
        ax.set_yticks(t2[:: max(1, len(t2) // 10)])
        ax.set_xlim(D[0] - step_d / 2, D[-1] + step_d / 2)
        ax.set_ylim(t2[0] - step_t / 2, t2[-1] + step_t / 2)
        ax.set_title(
            f'N = {N}  (Total Fasteners = {number_fasteners}, $D_{{max}}$ = {D_max:.2f} mm)',
            fontsize=11.5,
            fontweight='bold',
        )

        if idx // ncols == nrows - 1:
            ax.set_xlabel('Fastener Diameter D (mm)', fontsize=11)
        if idx % ncols == 0:
            ax.set_ylabel('Thickness t (mm)', fontsize=11)

        # Create per-subplot click tooltip
        annot = ax.annotate(
            '',
            xy=(0, 0),
            xytext=(15, 15),
            textcoords='offset points',
            bbox=dict(
                boxstyle='round,pad=0.45', fc='white', ec='black', lw=1.3, alpha=0.95
            ),
            arrowprops=dict(arrowstyle='->', color='black', lw=1.3),
            fontsize=8,
            fontweight='bold',
            zorder=10,
        )
        annot.set_visible(False)

        subplot_states.append(
            {
                'ax': ax,
                'annot': annot,
                'N': N,
                'number_fasteners': number_fasteners,
                'D_max': D_max,
                'bearing_stress_grid': bearing_stress_grid,
                'works_bearing': works_bearing,
                'MS_grid': MS_grid,
                'works_pull_push': works_pull_push,
                'works_geom': works_geom,
            }
        )

    for extra_idx in range(n_plots, len(axes_flat)):
        axes_flat[extra_idx].set_visible(False)

    # Interactive click handler across all 4 subplots
    def on_click(event):
        for state in subplot_states:
            ax = state['ax']
            annot = state['annot']

            if event.inaxes != ax:
                annot.set_visible(False)
                continue

            col = int(np.argmin(np.abs(D - event.xdata)))
            row = int(np.argmin(np.abs(t2 - event.ydata)))

            if (
                abs(D[col] - event.xdata) <= step_d / 2
                and abs(t2[row] - event.ydata) <= step_t / 2
            ):
                stress_val = state['bearing_stress_grid'][row, col]
                ms_val = state['MS_grid'][row, col]
                pass_b = state['works_bearing'][row, col]
                pass_pp = state['works_pull_push'][row, col]
                pass_g = state['works_geom'][row, col]
                d_max_val = state['D_max']

                overall = 'PASS' if (pass_b and pass_pp and pass_g) else 'FAIL'

                annot.xy = (D[col], t2[row])
                annot.set_text(
                    f'N={state["N"]} (Total={state["number_fasteners"]}) | D={D[col]:.2f} mm, t={t2[row]:.3f} mm -> {overall}\n'
                    f'• Bearing (Cold): {stress_val:.1f} / {sigma_critical} MPa ({"OK" if pass_b else "FAIL"})\n'
                    f'• Pull/Push MS (Hot): {ms_val:.2f} ({"OK" if pass_pp else "FAIL"})\n'
                    f'• Geom (D ≤ {d_max_val:.2f}): {"OK" if pass_g else "EXCEEDS"}'
                )

                x_offset = -245 if col > len(D) * 0.55 else 15
                y_offset = -65 if row > len(t2) * 0.65 else 15
                annot.set_position((x_offset, y_offset))
                annot.set_visible(True)
            else:
                annot.set_visible(False)

        fig.canvas.draw_idle()

    fig.canvas.mpl_connect('button_press_event', on_click)

    legend_handles = [
        plt.Rectangle(
            (0, 0), 1, 1, color='#2ecc71', alpha=0.85, label='Pass Both Checks'
        ),
        plt.Rectangle(
            (0, 0), 1, 1, color='#e74c3c', alpha=0.85, label='Fail (≥ 1 Check)'
        ),
        plt.Line2D(
            [0],
            [0],
            color='black',
            linestyle='--',
            linewidth=1.8,
            label=f'Bearing Limit (< {sigma_critical} MPa)',
        ),
        plt.Line2D(
            [0],
            [0],
            color='#8e44ad',
            linestyle=':',
            linewidth=2.2,
            label='Pull/Push Limit (MS ≥ 0)',
        ),
        plt.Line2D(
            [0],
            [0],
            color='#2980b9',
            linestyle='-.',
            linewidth=2.2,
            label='Max Diameter Limit ($D_{max}$)',
        ),
    ]

    fig.suptitle(
        f'Combined Bearing & Pull/Push Feasibility for N = 2..5 (M = {M}, incl. Thermal Loads — Click any cell)',
        fontsize=14,
        fontweight='bold',
        y=0.98,
    )
    fig.legend(
        handles=legend_handles,
        loc='upper center',
        bbox_to_anchor=(0.5, 0.945),
        ncol=5,
        frameon=True,
        fontsize=9.5,
    )

    plt.tight_layout(rect=[0, 0, 1, 0.91])
    plt.show()


if __name__ == '__main__':
    M = 1                  # Number of columns (one side)
    N_values = [2, 3, 4, 5]
    w = 34.5               # Total width [mm]
    sigma_critical = 359   # Bearing yield stress [MPa] (Al7075-T6)
    safety_factor = 1.4    # Pull/push safety factor
    Y = 530 * 10**6        # Tension yield stress [Pa]

    D = np.linspace(1.0, 8.0, 15)     # Diameter range [mm]
    t2 = np.linspace(0.05, 10.0, 50)  # Thickness range [mm]

    plot_combined_feasibility_grid(
        D=D,
        t2=t2,
        N_values=N_values,
        M=M,
        w=w,
        sigma_critical=sigma_critical,
        safety_factor=safety_factor,
        Y=Y,
        enforce_D_max_in_cells=True,
    )