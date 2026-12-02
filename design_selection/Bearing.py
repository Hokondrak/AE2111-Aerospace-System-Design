import math
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np


def compute_bearing_feasibility(D, t2, M=1, N=2, w=34.5, sigma_critical=359):
  """Computes bearing stress grid, boolean feasibility mask, critical thickness curve, and D_max."""
  D_max = w / (2.5 * N + 0.5)

  g = 9.81
  J = 1.5
  Fy = 4.53 * 2 * g * J
  Fz = 4.53 * 6 * g * J
  P = math.sqrt((100 / 99) * (Fy**2 + Fz**2))
  Fx = P / 10

  Number_fasteners = 2 * M * N
  P_i = math.sqrt((Fx / Number_fasteners) ** 2 + (Fy / Number_fasteners) ** 2)

  D_grid, T_grid = np.meshgrid(D, t2)
  bearing_stress_grid = P_i / (D_grid * T_grid)
  works_grid = bearing_stress_grid < sigma_critical

  return bearing_stress_grid, works_grid, P_i, D_max


def plot_bearing_feasibility(D, t2, stress_grid, sigma_critical, M, N, P_i, D_max):
  """Plots a discrete feasibility grid for bearing stress across combinations of D and t2."""
  D_grid, T_grid = np.meshgrid(D, t2)
  works_grid = stress_grid < sigma_critical

  fig, ax = plt.subplots(figsize=(10, 6))
  cmap = mcolors.ListedColormap(['#e74c3c', '#2ecc71'])

  ax.pcolormesh(
      D_grid,
      T_grid,
      works_grid.astype(int),
      cmap=cmap,
      vmin=0,
      vmax=1,
      shading='nearest',
      edgecolors='white',
      linewidth=1.5,
      alpha=0.85,
  )

  D_fine = np.linspace(D[0], D[-1], 200)
  t_crit = P_i / (D_fine * sigma_critical)
  ax.plot(D_fine, t_crit, color='black', linestyle='--', linewidth=2)
  ax.axvline(x=D_max, color='#2980b9', linestyle='-.', linewidth=2.5)

  ax.set_xticks(D)
  ax.set_yticks(t2)

  step_d = D[1] - D[0] if len(D) > 1 else 0.1
  step_t = t2[1] - t2[0] if len(t2) > 1 else 0.05

  x_min = min(D[0], D_max) - step_d / 2
  x_max = max(D[-1], D_max) + step_d / 2
  ax.set_xlim(x_min, x_max)
  ax.set_ylim(t2[0] - step_t / 2, t2[-1] + step_t / 2)

  ax.set_xlabel('Fastener Diameter D (mm)', fontsize=12)
  ax.set_ylabel('Thickness t2 (mm)', fontsize=12)
  ax.set_title(
      f'Bearing Stress Feasibility for M = {M}, N = {N} (Click any cell for stress)',
      fontsize=13,
  )

  annot = ax.annotate(
      '',
      xy=(0, 0),
      xytext=(15, 15),
      textcoords='offset points',
      bbox=dict(boxstyle='round,pad=0.5', fc='white', ec='black', lw=1.5, alpha=0.95),
      arrowprops=dict(arrowstyle='->', color='black', lw=1.5),
      fontsize=9,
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
      stress_val = stress_grid[row, col]
      status = 'SAFE' if stress_val < sigma_critical else 'EXCEEDS YIELD'

      annot.xy = (D[col], t2[row])
      annot.set_text(
          f'D = {D[col]:.2f} mm | t2 = {t2[row]:.4f} mm\n'
          f'Stress: {stress_val:.1f} MPa ({status})'
      )

      x_offset = -165 if col > len(D) * 0.65 else 15
      y_offset = -45 if row > len(t2) * 0.75 else 15
      annot.set_position((x_offset, y_offset))
      annot.set_visible(True)
    else:
      annot.set_visible(False)

    fig.canvas.draw_idle()

  fig.canvas.mpl_connect('button_press_event', on_click)

  legend_handles = [
      plt.Rectangle((0, 0), 1, 1, color='#2ecc71', alpha=0.85, label=f'Safe (< {sigma_critical} MPa Yield)'),
      plt.Rectangle((0, 0), 1, 1, color='#e74c3c', alpha=0.85, label=f'Exceeds Yield (>= {sigma_critical} MPa)'),
      plt.Line2D([0], [0], color='black', linestyle='--', linewidth=2, label='Yield Stress Threshold'),
      plt.Line2D([0], [0], color='#2980b9', linestyle='-.', linewidth=2.5, label=f'Max Diameter Limit ({D_max:.2f} mm)'),
  ]
  ax.legend(handles=legend_handles, loc='upper right')

  plt.tight_layout()
  plt.show()


if __name__ == '__main__':
  M = 1
  N = 2
  w = 34.5
  sigma_critical = 359

  D = np.linspace(1.0, 13.0, 13)
  t2 = np.arange(1, 50) * 0.005

  bearing_stress_grid, _, P_i, D_max = compute_bearing_feasibility(D, t2, M, N, w, sigma_critical)
  print(f'Maximum allowable diameter D_max for N={N}: {D_max:.2f} mm')
  plot_bearing_feasibility(D, t2, bearing_stress_grid, sigma_critical, M, N, P_i, D_max)