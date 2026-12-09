from pathlib import Path
from types import SimpleNamespace

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from design_space import Material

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

## Materials: the same list as in design_space.py. That list sits under its `if __name__ == "__main__":`,
## so it cannot be imported and is repeated here. Tanks and shell are made of the same material.
# rho          : Material density [kg/m^3]
# E            : Young's modulus [Pa]
# sigma_yield  : Yield strength [Pa]
# poissonratio : Poisson's ratio [-]
materials = [
    Material("Aluminum 2219-T87", 2840, 72e9, 331e6, 0.3365),
    Material("Titanium 6Al-4V", 4410, 110e9, 786e6, 0.34),
]

##Resizing into a donut:

# R      : Major radius of the torus [m]
# r      : Internal minor radius of the torus [m]
# t      : Tank wall thickness [m]
# t_skin : Structural cylinder wall thickness [m]
# rho    : Material density [kg/m^3]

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
# nu    : Poisson's ratio [-]
# F     : Axial compressive force [N]
# SF    : Safety factor [-]
# m_wet : Spacecraft wet mass [kg]
# I     : Second moment of area [m^4]
# A     : Cross-sectional area [m^2]
#f_lat  : First minimum lateral frequency [hz]
#f_lon  : First minimum longitudinal frequenhcy [hz]
f_lat= 6
f_lon = 20
#worst case launch force is -6g
g0 = 9.80665  # [m/s^2]
def force(m):
    return 6 * g0 * m
SF = 1.5

# Second moment of area of a thin-walled cylinder [m^4] (valid for t << R)
def cylinder_I(R, t):
    return np.pi * R**3 * t

# Cross-sectional area of a thin-walled cylinder [m^2]
def cylinder_A(R, t):
    return 2 * np.pi * R * t

# Critical Euler column buckling stress, simply supported ends [Pa] (eq. 4.1)
def sigma_euler(t, R, L, E):
    return np.pi**2 * E * cylinder_I(R, t) / (cylinder_A(R, t) * L**2)

# p_shell : Pressure difference between the inner and outer wall of the cylinder [Pa]
#           The structural cylinder is not a pressure vessel (the propellant is in the torus), so p = 0, Q = 0.
# lam     : Half-wave parameter of the buckle pattern in k [-]
p_shell = 0.0

# Q, pressure term of the shell buckling stress [-] (eq. 4.3)
def shell_Q(p, E, R, t):
    return p / E * (R / t)**2

# k, buckling coefficient [-] (eq. 4.4)
def shell_k(lam, t, R, L, nu):
    return lam + 12 / np.pi**4 * L**4 / (R**2 * t**2) * (1 - nu**2) / lam

# The lam that minimises k (dk/dlam = 0): the shell buckles in its weakest mode
def shell_lam_min(t, R, L, nu):
    return np.sqrt(12 / np.pi**4 * L**4 / (R**2 * t**2) * (1 - nu**2))

# Critical shell buckling stress [Pa] (eq. 4.2)
def sigma_shell(t, R, L, E, nu, p=p_shell):
    Q = shell_Q(p, E, R, t)
    k = shell_k(shell_lam_min(t, R, L, nu), t, R, L, nu)
    return (1.983 - 0.983 * np.exp(-23.14 * Q)) * k * np.pi**2 * E / (12 * (1 - nu**2)) * (t / L)**2

# First-order lateral natural frequency [Hz]
def frequency_lateral(t, R, L, E, m_wet):
    I = cylinder_I(R, t)
    return 0.56 * np.sqrt(E * I / (m_wet * L**3))


# First-order longitudinal natural frequency [Hz]
def frequency_longitudinal(t, R, L, E, m_wet):
    A = 2 * np.pi * R * t
    return 0.25 * np.sqrt(E * A / (m_wet * L))


# t_min : Minimum manufacturable wall thickness, for both the tank wall t and the cylinder wall t_skin [m]
t_min = 1e-3

#mesh of possible design variables to find optimum tanks + shell combo
m_wet = 2282  # [kg] BOL wet mass (mbol in sc-model/spacecraft.py)

# Compressive launch stress in the structural cylinder, safety factor included [Pa]
def launch_stress(t_skin, R_skin):
    return SF * force(m_wet) / cylinder_A(R_skin, t_skin)

def mesh(lo, hi, step):
    """Evenly spaced values from lo to hi, both included, with the given step."""
    return np.linspace(lo, hi, int(round((hi - lo) / step)) + 1)

# Tanks + shell: ranges cover the passing designs of every material plus a fringe of failing ones.
# Wall thicknesses start at t_min, since thinner walls cannot be manufactured.
# The R and r steps must stay whole multiples of the t step (plot.py bins R_skin = R - r - t on that lattice).
# The aluminium mass is flat for R >= 1 m; widening R beyond 1.5 m was checked and only adds heavier designs.
R_range      = mesh(0.46, 1.5, 0.02)        # torus major radius [m]
r_range      = mesh(0.18, 0.45, 0.002)      # torus minor radius [m]
t_range      = mesh(t_min, 10e-3, 0.05e-3)  # tank wall thickness [m]
t_skin_range = mesh(t_min, 5e-3, 0.05e-3)   # cylinder wall thickness [m]

# Shell on its own: every cylinder radius and length the torus could leave for it
R_skin_range      = mesh(0.04, 1.3, 0.01)       # cylinder radius [m]
L_range           = mesh(1.5, 2.3, 0.01)        # cylinder length [m]
t_skin_range_fine = mesh(t_min, 5e-3, 0.01e-3)  # cylinder wall thickness [m] (cheap in 3D)


#evaluate all points for the above formulas, to see passing combinations.


def tank_checks(R, r, t, mat):
    # R = r divides by zero in sigma_tank; such designs already fail "shell fits in torus"
    with np.errstate(divide="ignore", invalid="ignore"):
        return {
            "tank volume":          volume_tanks(R, r) >= V_required,
            "shell fits in torus":  shell_geometry(R, r, t)[0] > 0,
            "tank pressure stress": SF * sigma_tank(R, r, t, p_req) <= mat.sigma_yield,
            "tank min thickness":   t >= t_min,
        }

def shell_checks(t_skin, R_skin, L, mat):
    # The shell functions take the CYLINDER's t, R, L (= t_skin, R_skin, L), so pass them by keyword.
    # R_skin <= 0 gives nan/inf; such designs already fail "shell fits in torus".
    with np.errstate(divide="ignore", invalid="ignore"):
        sigma_launch = launch_stress(t_skin, R_skin)
        return {
            "Euler column buckling":  sigma_launch <= sigma_euler(t=t_skin, R=R_skin, L=L, E=mat.E),
            "shell buckling":         sigma_launch <= sigma_shell(t=t_skin, R=R_skin, L=L, E=mat.E, nu=mat.poissonratio),
            "shell yield":            sigma_launch <= mat.sigma_yield,
            "shell min thickness":    t_skin >= t_min,
            "lateral frequency":      frequency_lateral(t=t_skin, R=R_skin, L=L, E=mat.E, m_wet=m_wet) >= f_lat,
            "longitudinal frequency": frequency_longitudinal(t=t_skin, R=R_skin, L=L, E=mat.E, m_wet=m_wet) >= f_lon,
        }

def evaluate_designs(R, r, t, t_skin, mat=None):
    """Pass/fail of every check, and tanks + shell mass, for design-variable arrays that broadcast.
    mat defaults to the selected (lightest) material, set at the bottom of this file."""
    if mat is None:
        mat = material
    R_skin, L = shell_geometry(R, r, t)
    checks = {**tank_checks(R, r, t, mat), **shell_checks(t_skin, R_skin, L, mat)}
    passes = np.logical_and.reduce(np.broadcast_arrays(*checks.values()))
    total_mass = mass_tanks(R, r, t, mat.rho) + mass_shell(R, r, t, t_skin, mat.rho)
    return checks, passes, total_mass

def utilisation(R, r, t, t_skin, mat):
    """Demand / allowed of every check for one design: below 1 passes, 1 is exactly at the limit."""
    R_skin, L = shell_geometry(R, r, t)
    sigma_launch = launch_stress(t_skin, R_skin)
    return {
        "tank volume":            V_required / volume_tanks(R, r),
        "shell fits in torus":    (r + t) / R,  # R_skin > 0 means r + t < R
        "tank pressure stress":   SF * sigma_tank(R, r, t, p_req) / mat.sigma_yield,
        "tank min thickness":     t_min / t,
        "Euler column buckling":  sigma_launch / sigma_euler(t=t_skin, R=R_skin, L=L, E=mat.E),
        "shell buckling":         sigma_launch / sigma_shell(t=t_skin, R=R_skin, L=L, E=mat.E, nu=mat.poissonratio),
        "shell yield":            sigma_launch / mat.sigma_yield,
        "shell min thickness":    t_min / t_skin,
        "lateral frequency":      f_lat / frequency_lateral(t=t_skin, R=R_skin, L=L, E=mat.E, m_wet=m_wet),
        "longitudinal frequency": f_lon / frequency_longitudinal(t=t_skin, R=R_skin, L=L, E=mat.E, m_wet=m_wet),
    }


# The full mesh is ~120 M designs, so evaluate it one torus radius R (and one block of r) at a
# time and keep, for every (R, r), the lightest passing pair of tank wall t and shell wall t_skin.
r_g, t_g, t_skin_g = np.meshgrid(r_range, t_range, t_skin_range, indexing="ij", sparse=True)
r_blocks = np.array_split(np.arange(r_range.size), 8)  # smaller blocks = less memory
R_skin_g, L_g, t_skin_g3 = np.meshgrid(R_skin_range, L_range, t_skin_range_fine, indexing="ij", sparse=True)

def optimise(mat):
    """Lightest passing tanks + shell design in the full mesh, for one material."""
    best_mass   = np.full((R_range.size, r_range.size), np.inf)  # lightest passing tanks + shell mass [kg]
    best_t      = np.full_like(best_mass, np.nan)                # tank wall of that design [m]
    best_t_skin = np.full_like(best_mass, np.nan)                # shell wall of that design [m]
    n_pass = {}
    n_pass_all = 0

    for i, R in enumerate(R_range):
        for block in r_blocks:
            checks, passes, total_mass = evaluate_designs(R, r_g[block], t_g, t_skin_g, mat)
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
    best_m_tanks = mass_tanks(R_2d, r_2d, best_t, mat.rho)
    best_m_shell = mass_shell(R_2d, r_2d, best_t, best_t_skin, mat.rho)

    # Shell on its own: lightest passing t_skin for every (R_skin, L)
    shell_only_checks = shell_checks(t_skin_g3, R_skin_g, L_g, mat)
    shell_passes = np.logical_and.reduce(np.broadcast_arrays(*shell_only_checks.values()))
    shell_only_mass = np.where(shell_passes, 2 * np.pi * R_skin_g * L_g * t_skin_g3 * mat.rho, np.inf).min(axis=2)
    # checks that still fail with the thickest wall: these are what rule out the failing shells
    shell_blockers = [name for name, ok in shell_only_checks.items()
                      if np.any(~np.broadcast_to(ok, shell_passes.shape)[..., -1] & ~np.isfinite(shell_only_mass))]

    res = SimpleNamespace(
        material=mat, best_mass=best_mass, best_t=best_t, best_t_skin=best_t_skin, feasible=feasible,
        best_m_tanks=best_m_tanks, best_m_shell=best_m_shell, n_pass=n_pass, n_pass_all=n_pass_all,
        shell_only_mass=shell_only_mass, shell_blockers=shell_blockers,
        # lightest passing design; stays None if no design passes
        R_best=None, r_best=None, t_best=None, t_skin_best=None, R_skin_best=None, L_best=None,
        m_tanks_best=None, m_shell_best=None, m_best=None,
    )
    if not feasible.any():
        return res

    i_best = np.unravel_index(np.argmin(best_mass), best_mass.shape)
    res.R_best, res.r_best = R_range[i_best[0]], r_range[i_best[1]]
    res.t_best, res.t_skin_best = best_t[i_best], best_t_skin[i_best]
    res.R_skin_best, res.L_best = shell_geometry(res.R_best, res.r_best, res.t_best)
    res.m_tanks_best, res.m_shell_best = best_m_tanks[i_best], best_m_shell[i_best]
    res.m_best = best_mass[i_best]

    # The lightest design at each R (with its best r): links the tank and shell charts
    has_design = feasible.any(axis=1)
    i_r = np.argmin(best_mass, axis=1)
    at_best_r = lambda grid_2d: grid_2d[np.arange(R_range.size), i_r][has_design]
    res.R_path, res.r_path, res.t_path = R_range[has_design], r_range[i_r][has_design], at_best_r(best_t)
    res.R_skin_path, res.L_path = shell_geometry(res.R_path, res.r_path, res.t_path)
    res.mass_path = {"Total": at_best_r(best_mass), "Tanks": at_best_r(best_m_tanks), "Shell": at_best_r(best_m_shell)}
    return res

def report(res):
    """Print the pass counts and the lightest passing design of one material."""
    n_total = R_range.size * r_range.size * t_range.size * t_skin_range.size
    print(f"\n===== {res.material.name} =====")
    print(f"{res.n_pass_all} / {n_total} designs pass all checks")
    for name, n in res.n_pass.items():
        print(f"  {name:<24} {n:>9} pass")

    if res.m_best is None:
        print("No design passes all checks.")
        return

    print("\nLightest passing design:")
    print(f"  torus  R = {res.R_best:.3f} m, r = {res.r_best:.3f} m, t = {res.t_best*1e3:.2f} mm")
    print(f"  shell  R_skin = {res.R_skin_best:.3f} m, L = {res.L_best:.3f} m, t_skin = {res.t_skin_best*1e3:.2f} mm")
    print(f"  mass   tanks = {res.m_tanks_best:.2f} kg, shell = {res.m_shell_best:.2f} kg, total = {res.m_best:.2f} kg")

    use_best = utilisation(res.R_best, res.r_best, res.t_best, res.t_skin_best, res.material)
    print("  check utilisation (demand / allowed):")
    for name, u in use_best.items():
        print(f"    {name:<24} {u:>5.0%}")

    # t and t_skin start at t_min, a requirement rather than a mesh choice, so only their upper edge is flagged
    for name, value, values, lower_is_limit in [("R", res.R_best, R_range, False), ("r", res.r_best, r_range, False),
                                                ("t", res.t_best, t_range, True),
                                                ("t_skin", res.t_skin_best, t_skin_range, True)]:
        if value == values[-1] or (value == values[0] and not lower_is_limit):
            print(f"  note: {name} is at the edge of its mesh range, widen it to check for a lighter design")


results_by_material = {}
for mat in materials:
    results_by_material[mat.name] = optimise(mat)
    report(results_by_material[mat.name])

# Selected material: the one with the lightest passing design. The module-level results below are
# its results, so `import shell` (plot.py) sees the same names as before.
material = min(materials, key=lambda m: results_by_material[m.name].best_mass.min())
selected = results_by_material[material.name]
rho = material.rho
best_mass, n_pass_all = selected.best_mass, selected.n_pass_all
R_best, r_best, t_best, t_skin_best = selected.R_best, selected.r_best, selected.t_best, selected.t_skin_best
m_best, m_tanks_best, m_shell_best = selected.m_best, selected.m_tanks_best, selected.m_shell_best

print("\n===== Material comparison (lightest passing tanks + shell) =====")
for name, res in results_by_material.items():
    mass = "no passing design" if res.m_best is None else (
        f"total = {res.m_best:7.2f} kg  (tanks {res.m_tanks_best:.2f}, shell {res.m_shell_best:.2f})")
    print(f"  {name:<20} {mass}")
print(f"Selected: {material.name}")


#plot passing designs, graded by mass
