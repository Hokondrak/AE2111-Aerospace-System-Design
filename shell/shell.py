from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

### Meteoroid Impact depth formula:

#t = projectile penetration depth [cm]
#m_p = mass projectile (g)
masses = np.array([1.35e-5, 1.025e-4, 6.645e-4, 4.031e-3])
#v_p = impact velocity [km/s]
v_p = 40 
#rho_p = projectile density [g/cm^3]
rho_p = 2.5
#k = cnst (mateiral)

def impact_depth(m_p,v_p,rho_p):
    K = 0.7 #from the reader
    return K * m_p**(0.352) * v_p**(0.875) * rho_p**(0.167)


results = impact_depth(masses, v_p, rho_p)
print(results)

sigma = 393e6
##Resizing into a donut:

# R      : Major radius of the torus [m]
# r      : Internal minor radius of the torus [m]
# t      : Tank wall thickness [m]
# t_skin : Structural cylinder wall thickness [m]
# rho    : Material density [kg/m^3]
rho = 2.855e3

# Calculate the combined mass of two toroidal fuel tanks [kg]
def mass_tanks(R, r, t, rho):
    return 8 * np.pi**2 * R * r * t * rho

def volume_tanks(R, r):
    return 4 * np.pi**2 * R * r**2
# p       : Internal differential tank pressure [Pa]
# p_req   : Required internal tank pressure [Pa]
# R       : Major radius of the torus [m]
# r       : Internal minor radius of the torus [m]
# t       : Tank wall thickness [m]

p_req = 2.1e6

# Maximum membrane stress at the inner equator of the torus [Pa]
def sigma_tank(R, r, t, p):
    return (p * r / (2 * t)) * ((2 * R - r) / (R - r))
# Required volume equivalent to two spheres of radius 0.7 m [m^3]
V_required = 2 * (4 / 3) * np.pi * 0.7**3

# Length occupied by subsystems other than the fuel tanks [m]
L_fixed = 0.6804

# Geometry of the internal structural cylinder, which sits in the hole of the torus
def shell_geometry(R, r, t):
    # Internal structural cylinder outer radius [m]
    R_skin = R - r - t

    # Total spacecraft length [m]
    L = L_fixed + 4 * (r + t)

    return R_skin, L

# Calculate the mass of the internal structural cylinder [kg]
def mass_shell(R, r, t, t_skin, rho):
    R_skin, L = shell_geometry(R, r, t)
    return 2 * np.pi * R_skin * L * t_skin * rho


## t     : Cylinder wall thickness [m]
# R     : Cylinder radius [m]
# L     : Cylinder length [m]
# E     : Young's modulus [Pa]
# F     : Axial compressive force [N]
# SF    : Safety factor [-]
# m_wet : Spacecraft wet mass [kg]
# I     : Second moment of area [m^4]
# A     : Cross-sectional area [m^2]
#f_lat  : First minimum lateral frequency [hz]
#f_lon  : First minimum longitudinal frequenhcy [hz]
f_lat= 6
f_lon = 20
E = 73.85e9
#worst case launch force is -6g
g0 = 9.80665  # [m/s^2]
def force(m):
    return 6 * g0 * m
SF = 1.5

# Second moment of area of a thin-walled cylinder [m^4] (valid for t << R)
def cylinder_I(R, t):
    return np.pi * R**3 * t

# Critical shell buckling stress [Pa]
def sigma_buckling(t, R, L, E):
    return E * (9 * (t / R)**1.6 + 0.16 * (t / L)**1.3)

# First-order lateral natural frequency [Hz]
def frequency_lateral(t, R, L, E, m_wet):
    I = cylinder_I(R, t)
    return 0.56 * np.sqrt(E * I / (m_wet * L**3))


# First-order longitudinal natural frequency [Hz] 
def frequency_longitudinal(t, R, L, E, m_wet):
    A = 2 * np.pi * R * t
    return 0.25 * np.sqrt(E * A / (m_wet * L))


#mesh of possible design variables to find optimum tanks + shell combo
m_wet = 2282  # [kg] BOL wet mass (mbol in sc-model/spacecraft.py)

# Tanks + shell: ranges cover the passing designs plus a fringe of failing ones

R_range      = np.linspace(0.46, 1.5, 53)       # torus major radius [m], 0.02 m steps
r_range      = np.linspace(0.18, 0.45, 136)     # torus minor radius [m], 0.002 m steps
t_range      = np.linspace(1e-3, 10e-3, 181)    # tank wall thickness [m], 0.05 mm steps
t_skin_range = np.linspace(0.5e-3, 5e-3, 91)    # cylinder wall thickness [m], 0.05 mm steps

# Shell on its own: every cylinder radius and length the torus could leave for it
R_skin_range      = np.linspace(0.04, 1.3, 127)    # cylinder radius [m], 0.01 m steps
L_range           = np.linspace(1.5, 2.3, 81)      # cylinder length [m], 0.01 m steps
t_skin_range_fine = np.linspace(0.5e-3, 5e-3, 451) # cylinder wall thickness [m], 0.01 mm steps (cheap in 3D)


#evaluate all points for the above formulas, to see passing combinations.


def tank_checks(R, r, t):
    # R = r divides by zero in sigma_tank; such designs already fail "shell fits in torus"
    with np.errstate(divide="ignore", invalid="ignore"):
        return {
            "tank volume":          volume_tanks(R, r) >= V_required,
            "shell fits in torus":  shell_geometry(R, r, t)[0] > 0,
            "tank pressure stress": SF * sigma_tank(R, r, t, p_req) <= sigma,
        }

def shell_checks(t_skin, R_skin, L):
    # The shell functions take the CYLINDER's t, R, L (= t_skin, R_skin, L), so pass them by keyword.
    # R_skin <= 0 gives nan/inf; such designs already fail "shell fits in torus".
    with np.errstate(divide="ignore", invalid="ignore"):
        sigma_launch = SF * force(m_wet) / (2 * np.pi * R_skin * t_skin)  # compressive launch stress [Pa]
        return {
            "shell buckling":         sigma_launch <= sigma_buckling(t=t_skin, R=R_skin, L=L, E=E),
            "shell yield":            sigma_launch <= sigma,
            "lateral frequency":      frequency_lateral(t=t_skin, R=R_skin, L=L, E=E, m_wet=m_wet) >= f_lat,
            "longitudinal frequency": frequency_longitudinal(t=t_skin, R=R_skin, L=L, E=E, m_wet=m_wet) >= f_lon,
        }

def evaluate_designs(R, r, t, t_skin):
    """Pass/fail of every check, and tanks + shell mass, for design-variable arrays that broadcast."""
    R_skin, L = shell_geometry(R, r, t)
    checks = {**tank_checks(R, r, t), **shell_checks(t_skin, R_skin, L)}
    passes = np.logical_and.reduce(np.broadcast_arrays(*checks.values()))
    total_mass = mass_tanks(R, r, t, rho) + mass_shell(R, r, t, t_skin, rho)
    return checks, passes, total_mass

def utilisation(R, r, t, t_skin):
    """Demand / allowed of every check for one design: below 1 passes, 1 is exactly at the limit."""
    R_skin, L = shell_geometry(R, r, t)
    sigma_launch = SF * force(m_wet) / (2 * np.pi * R_skin * t_skin)
    return {
        "tank volume":            V_required / volume_tanks(R, r),
        "shell fits in torus":    (r + t) / R,  # R_skin > 0 means r + t < R
        "tank pressure stress":   SF * sigma_tank(R, r, t, p_req) / sigma,
        "shell buckling":         sigma_launch / sigma_buckling(t=t_skin, R=R_skin, L=L, E=E),
        "shell yield":            sigma_launch / sigma,
        "lateral frequency":      f_lat / frequency_lateral(t=t_skin, R=R_skin, L=L, E=E, m_wet=m_wet),
        "longitudinal frequency": f_lon / frequency_longitudinal(t=t_skin, R=R_skin, L=L, E=E, m_wet=m_wet),
    }


# The full mesh is ~120 M designs, so evaluate it one torus radius R (and one block of r) at a
# time and keep, for every (R, r), the lightest passing pair of tank wall t and shell wall t_skin.
r_g, t_g, t_skin_g = np.meshgrid(r_range, t_range, t_skin_range, indexing="ij", sparse=True)
r_blocks = np.array_split(np.arange(r_range.size), 8)  # smaller blocks = less memory

best_mass   = np.full((R_range.size, r_range.size), np.inf)  # lightest passing tanks + shell mass [kg]
best_t      = np.full_like(best_mass, np.nan)                # tank wall of that design [m]
best_t_skin = np.full_like(best_mass, np.nan)                # shell wall of that design [m]
n_pass = {}
n_pass_all = 0

for i, R in enumerate(R_range):
    for block in r_blocks:
        checks, passes, total_mass = evaluate_designs(R, r_g[block], t_g, t_skin_g)
        for name, ok in checks.items():
            n_pass[name] = n_pass.get(name, 0) + np.broadcast_to(ok, passes.shape).sum()
        n_pass_all += passes.sum()

        # failing designs get infinite mass, so they can never be the lightest
        mass_passing = np.where(passes, total_mass, np.inf).reshape(block.size, -1)
        k = mass_passing.argmin(axis=1)
        j_t, j_t_skin = np.unravel_index(k, (t_range.size, t_skin_range.size))
        best_mass[i, block] = mass_passing[np.arange(block.size), k]
        best_t[i, block] = t_range[j_t]
        best_t_skin[i, block] = t_skin_range[j_t_skin]

feasible = np.isfinite(best_mass)  # (R, r) cells with at least one passing design
best_t[~feasible] = np.nan
best_t_skin[~feasible] = np.nan

R_2d, r_2d = np.meshgrid(R_range, r_range, indexing="ij")
best_m_tanks = mass_tanks(R_2d, r_2d, best_t, rho)
best_m_shell = mass_shell(R_2d, r_2d, best_t, best_t_skin, rho)

# Shell on its own: lightest passing t_skin for every (R_skin, L)
R_skin_g, L_g, t_skin_g3 = np.meshgrid(R_skin_range, L_range, t_skin_range_fine, indexing="ij", sparse=True)
shell_only_checks = shell_checks(t_skin_g3, R_skin_g, L_g)
shell_passes = np.logical_and.reduce(np.broadcast_arrays(*shell_only_checks.values()))
shell_only_mass = np.where(shell_passes, 2 * np.pi * R_skin_g * L_g * t_skin_g3 * rho, np.inf).min(axis=2)
# checks that still fail with the thickest wall: these are what rule out the failing shells
shell_blockers = [name for name, ok in shell_only_checks.items()
                  if np.any(~np.broadcast_to(ok, shell_passes.shape)[..., -1] & ~np.isfinite(shell_only_mass))]

n_total = R_range.size * r_range.size * t_range.size * t_skin_range.size
print(f"\n{n_pass_all} / {n_total} designs pass all checks")
for name, n in n_pass.items():
    print(f"  {name:<24} {n:>9} pass")

if feasible.any():
    i_best = np.unravel_index(np.argmin(best_mass), best_mass.shape)
    R_best, r_best = R_range[i_best[0]], r_range[i_best[1]]
    t_best, t_skin_best = best_t[i_best], best_t_skin[i_best]
    R_skin_best, L_best = shell_geometry(R_best, r_best, t_best)
    m_tanks_best, m_shell_best = best_m_tanks[i_best], best_m_shell[i_best]
    m_best = best_mass[i_best]

    print("\nLightest passing design:")
    print(f"  torus  R = {R_best:.3f} m, r = {r_best:.3f} m, t = {t_best*1e3:.2f} mm")
    print(f"  shell  R_skin = {R_skin_best:.3f} m, L = {L_best:.3f} m, t_skin = {t_skin_best*1e3:.2f} mm")
    print(f"  mass   tanks = {m_tanks_best:.2f} kg, shell = {m_shell_best:.2f} kg, total = {m_best:.2f} kg")

    use_best = utilisation(R_best, r_best, t_best, t_skin_best)
    print("  check utilisation (demand / allowed):")
    for name, u in use_best.items():
        print(f"    {name:<24} {u:>5.0%}")

    for name, value, values in [("R", R_best, R_range), ("r", r_best, r_range),
                                ("t", t_best, t_range), ("t_skin", t_skin_best, t_skin_range)]:
        if value in (values[0], values[-1]):
            print(f"  note: {name} is at the edge of its mesh range, widen it to check for a lighter design")

    # The lightest design at each R (with its best r): links the tank and shell charts
    has_design = feasible.any(axis=1)
    i_r = np.argmin(best_mass, axis=1)
    at_best_r = lambda grid_2d: grid_2d[np.arange(R_range.size), i_r][has_design]
    R_path, r_path, t_path = R_range[has_design], r_range[i_r][has_design], at_best_r(best_t)
    R_skin_path, L_path = shell_geometry(R_path, r_path, t_path)
    mass_path = {"Total": at_best_r(best_mass), "Tanks": at_best_r(best_m_tanks), "Shell": at_best_r(best_m_shell)}


#plot passing designs, graded by mass
