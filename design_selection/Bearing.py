import math
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
from lug import thermal_force_cold

def compute_bearing_feasibility(
    D,
    t2,
    M=1,
    N=2,
    w=34.5,
    sigma_critical=359,
    number_fasteners=None,
    thermal_kwargs=None,
):
  """Computes bearing stress grid, boolean feasibility mask, fastener load grid P_i_grid, and D_max."""
  if thermal_kwargs is None:
    thermal_kwargs = {}

  if number_fasteners is None:
    number_fasteners = 2 * M * N

  D_max = w / (2.5 * N + 0.5)

  g = 9.81
  J = 1.5
  Fy = 4.53 * 2 * g * J
  Fz = 4.53 * 6 * g * J
  P = math.sqrt((100 / 99) * (Fy**2 + Fz**2))
  Fx = P / 10

  D_grid, T_grid = np.meshgrid(D, t2)

  F_th_cold = np.abs(thermal_force_cold(T_grid / 1000.0, D_grid / 1000.0, **thermal_kwargs))
  F_th_comp = F_th_cold / np.sqrt(2.0)

  P_i_grid = np.sqrt(
      (Fx / number_fasteners + F_th_comp) ** 2
      + (Fy / number_fasteners + F_th_comp) ** 2
  )

  bearing_stress_grid = P_i_grid / (D_grid * T_grid)
  works_grid = bearing_stress_grid < sigma_critical

  return bearing_stress_grid, works_grid, P_i_grid, D_max