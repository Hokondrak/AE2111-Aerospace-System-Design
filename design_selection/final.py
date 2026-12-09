import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np

from Bearing import compute_bearing_feasibility
from Pull_push import compute_pull_push_feasibility


def plot_combined_feasibility_grid(
    D,
    t2,
    N_values=(2, 4),
    M=1,
    w=34.5,
    h=12.0,
    sigma_critical=359,
    safety_factor=1.4,
    Y=530 * 10**6,
    enforce_D_max_in_cells=True,
    thermal_kwargs_bearing=None,
    thermal_kwargs_pull_push=None,
    save_path='feasibility_M1.png',
):
    """Plots a vertically stacked grid of combined bearing and pull/push-through
    feasibility charts, saves a high-res PNG, and supports interactive click inspection.
    """
    n_plots = len(N_values)
    ncols = 1
    nrows = n_plots

    fig, axes = plt.subplots(
        nrows, ncols, figsize=(8.2, 3.8 * nrows), sharex=True, sharey=True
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

        # 1. Run Bearing Check
        bearing_stress_grid, works_bearing, _, D_max = compute_bearing_feasibility(
            D,
            t2,
            M=M,
            N=N,
            w=w,
            h=h,
            sigma_critical=sigma_critical,
            number_fasteners=number_fasteners,
            thermal_kwargs=thermal_kwargs_bearing,
        )

        # 2. Run Pull/Push-Through Check
        MS_grid, works_pull_push = compute_pull_push_feasibility(
            D,
            M,
            N,
            t2,
            safety_factor=safety_factor,
            Y=Y,
            thermal_kwargs=thermal_kwargs_pull_push,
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
            alpha=0.88,
            zorder=1,
        )

        # 5. Plot Bearing Critical Contour
        ax.contour(
            D_grid,
            T_grid,
            bearing_stress_grid,
            levels=[sigma_critical],
            colors='black',
            linestyles='--',
            linewidths=2.2,
            zorder=3,
        )

        # 6. Plot Pull/Push-Through Critical Contour
        ax.contour(
            D_grid,
            T_grid,
            MS_grid,
            levels=[0.0],
            colors='#8e44ad',
            linestyles=':',
            linewidths=2.6,
            zorder=4,
        )

        # 7. Plot Max Diameter Limit Line (if within plotted D range)
        ax.axvline(
            x=D_max,
            color='#2980b9',
            linestyle='-.',
            linewidth=2.5,
            zorder=5,
        )

        gov_axis = 'h' if (h / (2.5 * M + 0.5)) <= (w / (2.5 * N + 0.5)) else 'w'

        # Formatting (show all 5 D ticks since D has 5 values)
        ax.set_xticks(D)
        ax.set_yticks(t2[:: max(1, len(t2) // 6)])
        ax.tick_params(axis='both', labelsize=10.5)
        ax.set_xlim(D[0] - step_d / 2, D[-1] + step_d / 2)
        ax.set_ylim(t2[0] - step_t / 2, t2[-1] + step_t / 2)
        ax.set_title(
            f'N = {N}  (Total = {number_fasteners}, $D_{{max}}$ = {D_max:.2f} mm [{gov_axis}-limited])',
            fontsize=11.5,
            fontweight='bold',
            pad=5,
        )

        if idx == nrows - 1:
            ax.set_xlabel('Fastener Diameter D (mm)', fontsize=11.5, fontweight='bold')
        ax.set_ylabel('Thickness t (mm)', fontsize=11.5, fontweight='bold')

        # Highlight marker for the clicked cell center
        marker, = ax.plot(
            [], [], marker='o', markersize=7.5, color='yellow',
            markeredgecolor='black', markeredgewidth=1.5, zorder=50
        )

        # Unclipped high-zorder tooltip
        annot = ax.annotate(
            '',
            xy=(0, 0),
            xytext=(15, 15),
            textcoords='offset points',
            bbox=dict(
                boxstyle='round,pad=0.5', fc='white', ec='black', lw=1.5, alpha=0.98
            ),
            arrowprops=dict(arrowstyle='->', color='black', lw=1.5),
            fontsize=8.5,
            fontweight='bold',
            annotation_clip=False,
            zorder=100,
        )
        annot.set_visible(False)

        subplot_states.append(
            {
                'ax': ax,
                'annot': annot,
                'marker': marker,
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

    # Interactive click handler across stacked subplots
    def on_click(event):
        for state in subplot_states:
            ax = state['ax']
            annot = state['annot']
            marker = state['marker']

            if event.inaxes != ax or event.xdata is None or event.ydata is None:
                annot.set_visible(False)
                marker.set_data([], [])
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

                marker.set_data([D[col]], [t2[row]])
                annot.xy = (D[col], t2[row])
                info_text = (
                    f'N={state["N"]} (Total={state["number_fasteners"]}) | D={D[col]:.2f} mm, t={t2[row]:.3f} mm -> {overall}\n'
                    f'• Bearing (Cold): {stress_val:.1f} / {sigma_critical} MPa ({"OK" if pass_b else "FAIL"})\n'
                    f'• Pull/Push MS (Hot): {ms_val:.2f} ({"OK" if pass_pp else "FAIL"})\n'
                    f'• Geom (D ≤ {d_max_val:.2f}): {"OK" if pass_g else "EXCEEDS"}'
                )
                annot.set_text(info_text)

                x_offset = -245 if col > len(D) * 0.5 else 15
                y_offset = -65 if row > len(t2) * 0.6 else 15
                annot.set_position((x_offset, y_offset))
                annot.set_visible(True)

                print("\n" + info_text)
            else:
                annot.set_visible(False)
                marker.set_data([], [])

        fig.canvas.draw()
        fig.canvas.flush_events()

    fig.canvas.mpl_connect('button_press_event', on_click)

    legend_handles = [
        plt.Rectangle(
            (0, 0), 1, 1, color='#2ecc71', alpha=0.88, label='Pass Both Checks'
        ),
        plt.Rectangle(
            (0, 0), 1, 1, color='#e74c3c', alpha=0.88, label='Fail (≥ 1 Check)'
        ),
        plt.Line2D(
            [0],
            [0],
            color='black',
            linestyle='--',
            linewidth=2.2,
            label=f'Bearing Limit (< {sigma_critical} MPa)',
        ),
        plt.Line2D(
            [0],
            [0],
            color='#8e44ad',
            linestyle=':',
            linewidth=2.6,
            label='Pull/Push Limit (MS ≥ 0)',
        ),
        plt.Line2D(
            [0],
            [0],
            color='#2980b9',
            linestyle='-.',
            linewidth=2.5,
            label='Max Diameter Limit ($D_{max}$)',
        ),
    ]

    n_label = ', '.join(str(n) for n in N_values)
    fig.suptitle(
        f'Combined Bearing & Pull/Push Feasibility for N = {n_label} (M = {M}, w = {w} mm, h = {h} mm)',
        fontsize=12.5,
        fontweight='bold',
        y=0.985,
    )
    fig.legend(
        handles=legend_handles,
        loc='upper center',
        bbox_to_anchor=(0.5, 0.945),
        ncol=3,
        frameon=True,
        fontsize=9.5,
        columnspacing=1.2,
        handletextpad=0.5,
    )

    plt.subplots_adjust(
        left=0.11, right=0.97, bottom=0.08, top=0.84, hspace=0.16
    )

    if save_path is not None:
        fig.savefig(save_path, dpi=300, bbox_inches='tight', pad_inches=0.05)
        print(f'Saved image to {save_path}')

    plt.show()


if __name__ == '__main__':
    M = 1                  # Number of columns (one side)
    N_values = [2, 4]      # Stacked vertically (N = 2 on top, N = 4 on bottom)
    w = 34.5               # Total width [mm]
    h = 12.0               # Available orthogonal length [mm]
    sigma_critical = 359   # Bearing yield stress [MPa]
    safety_factor = 1.4    # Pull/push safety factor
    Y = 530 * 10**6        # Tension yield stress [Pa]

    D = np.linspace(2.0, 4.5, 6)       # Diameter range [mm]
    t2 = np.linspace(0.05, 2.05, 21)   # Thickness range [mm]

    plot_combined_feasibility_grid(
        D=D,
        t2=t2,
        N_values=N_values,
        M=M,
        w=w,
        h=h,
        sigma_critical=sigma_critical,
        safety_factor=safety_factor,
        Y=Y,
        enforce_D_max_in_cells=True,
        save_path='feasibility_M1.png',
    )