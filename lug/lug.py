from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

###Inputs
#Force
f_y = 4.53 * 2 * 9.81 * 0.5
f_z = 4.52 * 6 * 9.81 * 0.5
m_x = 117.85     # [N m] moment about x (normal to the lug plate), per lug 
Ftu = f_z
Fbry = f_y
Fu = f_y

#Geometry
y = None
l_over_d = 3     # lug base to hole centre: l = 3 * d
w = None
d = None
t = None

#material
sigma_y = 500e6 #Pa
rho = 2810    # [kg/m^3] aluminium (7075-T6)

#safety
SF = 1.5      # safety factor 
FF = 1.15     # fitting factor 

#limits (fit / manufacturing) 
d_bolt_min = 3.2e-3   # [m] smallest hole: clearance hole for an M3 bolt
gap_min    = 2e-3     # [m] smallest distance from the hole edge to the lug base
t_manuf    = 2e-3     # [m] thinnest plate that can be manufactured

#MoI
I_p = None
I = None

#Geometry Coeffs.
k_e = None
# Kt vs W/D chart, curve 2, approximated by linear splines
KT_W_D = np.array([1.0, 2.5, 5.0])
KT_VAL = np.array([1.00, 0.91, 0.74])

def kt_func(w_d):
    """Kt from W/D; clamped to the chart's end values outside 1 <= W/D <= 5."""
    return np.interp(w_d, KT_W_D, KT_VAL)

# Kbru vs e/D chart, one linear spline per D/t curve: D/t -> (e/D points, Kbru points)
KBRU_CURVES = {
    2:  (np.array([0.5, 1.0, 1.5, 2.0, 3.45]),      np.array([0.0, 0.86, 1.50, 1.95, 2.80])),
    3:  (np.array([0.5, 1.0, 1.5, 2.0, 2.6, 4.0]),  np.array([0.0, 0.86, 1.50, 1.95, 2.27, 2.75])),
    4:  (np.array([0.5, 1.0, 1.5, 2.0, 2.6, 4.0]),  np.array([0.0, 0.86, 1.50, 1.92, 2.17, 2.52])),
    5:  (np.array([0.5, 1.0, 1.5, 2.0, 2.6, 4.0]),  np.array([0.0, 0.86, 1.47, 1.86, 2.06, 2.30])),
    6:  (np.array([0.5, 1.0, 1.4, 2.0, 2.8, 4.0]),  np.array([0.0, 0.86, 1.33, 1.78, 1.98, 2.07])),
    7:  (np.array([0.5, 1.0, 1.4, 2.4]),            np.array([0.0, 0.86, 1.25, 1.68])),
    8:  (np.array([0.5, 1.0, 1.4, 2.4]),            np.array([0.0, 0.86, 1.20, 1.52])),
    9:  (np.array([0.5, 1.05, 1.4, 2.4]),           np.array([0.0, 0.88, 1.13, 1.40])),
    10: (np.array([0.5, 1.05, 1.4, 2.4]),           np.array([0.0, 0.86, 1.07, 1.26])),
    15: (np.array([0.5, 1.0, 1.5, 2.4]),            np.array([0.0, 0.60, 0.77, 0.84])),
    20: (np.array([0.5, 1.0, 1.6, 2.4]),            np.array([0.0, 0.45, 0.58, 0.63])),
    25: (np.array([0.5, 1.0, 1.6, 2.4]),            np.array([0.0, 0.37, 0.47, 0.50])),
    30: (np.array([0.5, 1.0, 1.6, 2.4]),            np.array([0.0, 0.30, 0.38, 0.41])),
}


def interp_family(x, p, curves):
    ps = sorted(curves)
    p = np.clip(p, ps[0], ps[-1])
    k = 0
    for p_lo, p_hi in zip(ps[:-1], ps[1:]):
        k_lo = np.interp(x, *curves[p_lo])          # read the lower curve at x
        k_hi = np.interp(x, *curves[p_hi])          # read the upper curve at x
        frac = (p - p_lo) / (p_hi - p_lo)           # 0 on the lower curve, 1 on the upper
        between = (p >= p_lo) & (p <= p_hi)
        k = np.where(between, k_lo + frac * (k_hi - k_lo), k)
    return k

def kbru_func(e_d, d_t, t):
    """Kbru from e/D and D/t (chart range e/D 0.5-4, D/t 2-30)."""
    k = interp_family(e_d, d_t, KBRU_CURVES)
    return np.where(t >= 12.7e-3, np.minimum(k, 2.0), k)


# Kbry vs e/D chart (Fig D1.14, all materials), one linear spline per t/D curve
KBRY_CURVES = {
    0.06: (np.array([0.5, 0.73, 1.0, 1.5, 2.2, 4.0]), np.array([0.0, 0.48, 0.68, 0.88, 0.96, 1.00])),
    0.08: (np.array([0.5, 0.75, 1.0, 1.5, 2.2, 4.0]), np.array([0.0, 0.50, 0.77, 0.98, 1.09, 1.14])),
    0.10: (np.array([0.5, 0.75, 1.0, 1.5, 2.2, 4.0]), np.array([0.0, 0.50, 0.82, 1.06, 1.20, 1.25])),
    0.12: (np.array([0.5, 0.75, 1.0, 1.5, 2.2, 4.0]), np.array([0.0, 0.50, 0.84, 1.12, 1.27, 1.33])),
    0.15: (np.array([0.5, 0.75, 1.0, 1.5, 2.2, 4.0]), np.array([0.0, 0.50, 0.86, 1.20, 1.35, 1.42])),
    0.20: (np.array([0.5, 0.75, 1.0, 1.5, 2.0, 2.8, 4.0]), np.array([0.0, 0.50, 0.88, 1.28, 1.42, 1.49, 1.52])),
    0.30: (np.array([0.5, 0.75, 1.0, 1.5, 2.0, 2.8, 4.0]), np.array([0.0, 0.50, 0.90, 1.38, 1.52, 1.61, 1.64])),
    0.40: (np.array([0.5, 0.75, 1.0, 1.5, 2.0, 2.8, 4.0]), np.array([0.0, 0.50, 0.90, 1.42, 1.58, 1.67, 1.71])),
    0.60: (np.array([0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 4.0]), np.array([0.0, 0.50, 0.90, 1.43, 1.60, 1.69, 1.76])),
}

def kbry_func(e_d, t_d):
    """Kbry from e/D and t/D (chart range e/D 0.5-4, t/D 0.06-0.6+)."""
    return interp_family(e_d, t_d, KBRY_CURVES)


# Ktu vs Aav/Abr chart (Fig D1.15), curve 11, approximated by linear splines
KTU_AAV_ABR = np.array([0, 0.25, 0.6, 1.0, 1.4])
KTU_VAL     = np.array([0, 0.30, 0.45, 0.52, 0.53])

def aav_over_abr(w, d, e):
    a1 = a4 = w / 2 - (d / 2) * np.sin(np.pi / 4)
    a2 = a3 = e - d / 2
    a_av = 6 / (3 / a1 + 1 / a2 + 1 / a3 + 1 / a4)
    return a_av / d   # Abr per unit thickness = D

def ktu_func(w, d, e):
    return np.interp(aav_over_abr(w, d, e), KTU_AAV_ABR, KTU_VAL)



#Areas
def bearing_area(d, t):  #Abr
    return d * t

def net_tension_area(w, d, t):  #At
    return (w - d) * t


### whatever
def sig_x(m_x, y, I_p):
    return (m_x * y) / I_p

def sig_y(f_y, w, d, t, k_e):
    return (0.5 * f_y) / (k_e * net_tension_area(w, d, t))

def sig_z(f_z, l, w, I):
    length = np.arange(0, l, 0.01)
    return (f_z * 0.5 * length * 0.5 * w) / I


#failure formulas hole
def sig_t_max(Fy, w, d, t, kt):  #Maximum Tensile Stress
    return Fy / (kt * net_tension_area(w, d, t))

def sig_br_max(Ftu, d, t, kbru):  #Shear Out Bearing
    return Ftu / (kbru * bearing_area(d, t))

def sig_cy_max(Fbry, d, t):  #Bushing Yield
    return Fbry / (1.85 * bearing_area(d, t))

def sig_ty_max(Fu, d, t, kbry):  #Bolt Shear Strength
    return Fu / (kbry * bearing_area(d, t))

def sig_tu_max(Ftu, d, t, ktu):  #Bolt Bending Strength
    return Ftu / (ktu * bearing_area(d, t))

#failure formulas root
def sig_bending_root(f_z, m_x, l, w, t):  #In-plane bending at the root from the transverse load and M_x
    M = f_z * l + abs(m_x)    # bending moment at the root, worst case, same sign moment and force
    c = w / 2                 # distance from the neutral axis to the outer edge
    I = t * w**3 / 12         # second moment of area of the root section 
    return M * c / I

def sig_axial_root(f_y, w, t):  #Axial stress at the root from the axial load
    return f_y / (w * t)

def tau_shear_root(f_z, w, t):  #Peak transverse shear stress at the root
    return 1.5 * f_z / (w * t)

def sig_von_mises(sigma, tau):  #Equivalent stress from a normal and a shear stress
    return np.sqrt(sigma**2 + 3 * tau**2)

def mass(t, l, w, d, rho):
    # rectangle from base to hole centre + half-disc round end (radius w/2) - hole
    return ((l * w) + 0.5 * np.pi * (0.5 * w)**2 - np.pi * (0.5 * d)**2) * t * rho

#Find Optimal w, t, d so that sigma_y is just satisfied.


#design space:

# All in metres. 
t_list = np.arange(0.05e-3, 3e-3, 0.05e-3)   # thickness       0.05 - 3 mm, step 0.05 mm
l_list = np.arange(1e-3, 50e-3, 1e-3)        # length          1 - 50 mm,  step 1 mm 
w_list = np.arange(25e-3, 60e-3, 0.5e-3)     # width           25 - 60 mm, step 0.5 mm  (below ~29 mm nothing passes)
d_list = np.arange(2e-3, 30e-3, 0.5e-3)      # hole diameter   2 - 30 mm,  step 0.5 mm  (d_bolt_min = 3.2 mm)

# Grid over (w, d, t)
# Indexing is [i_w, i_d, i_t].
W, D, T = np.meshgrid(w_list, d_list, t_list, indexing='ij', sparse=True)
E = W / 2          # round-ended lug: outer radius e is fixed at half the width
L = l_over_d * D   # base to hole centre is fixed at l_over_d hole diameters

with np.errstate(divide='ignore', invalid='ignore'):
    sigst  = sig_t_max(f_y, W, D, T, kt_func(W / D))                    # [w, d, t]
    sigsbr = sig_br_max(Ftu, D, T, kbru_func(E / D, D / T, T))          # [w, d, t]
    sigscy = sig_cy_max(Fbry, D, T)                                     # [1, d, t]
    #sigsty = sig_ty_max(Fu, D, T, kbry_func(E / D, T / D))             # [w, d, t]
    #sigstu = sig_tu_max(Ftu, D, T, ktu_func(W, D, E))                  # [w, d, t]

    sigbend = sig_bending_root(f_z, m_x, L, W, T)                       # [w, d, t]
    sigax   = sig_axial_root(f_y, W, T)                                 # [w, 1, t]
    tauroot = tau_shear_root(f_z, W, T)                                 # [w, 1, t]
    # Conservative: peak bending (outer edge) and peak shear (centre) are combined as if at the same point
    sigroot = sig_von_mises(sigbend + sigax, tauroot)                   # [w, d, t]

# --- Feasibility: every stress x SF x FF must stay below yield ---
# W > D is required: otherwise the net tension area is <= 0 and sigst comes out
# negative, which would wrongly count as "below yield". (With e = w/2 this also keeps e > d/2.)
# L - D/2 >= gap_min leaves room between the hole and the base (and keeps mass() positive).
# D >= d_bolt_min and T >= t_manuf are the smallest bolt and the thinnest plate we can use.
# The root check uses the von Mises stress of bending + axial + shear at the base of the lug.

k = SF * FF
feasible = ((W > D)                                                 # hole narrower than the lug
            & (L - D / 2 >= gap_min)                                    # gap between hole edge and base
            & (D >= d_bolt_min)                                         # minimum bolt size
            & (T >= t_manuf)                                            # minimum manufacturable thickness
            & (k * sigst < sigma_y) & (k * sigsbr < sigma_y) & (k * sigscy < sigma_y)
            & (k * sigroot < sigma_y))                                  # root: bending + axial + shear

# Heatmap over (w, d): smallest t that passes every check
t_min = np.full((len(w_list), len(d_list)), np.nan)
for i_w in range(len(w_list)):
    for i_d in range(len(d_list)):
        i_t = np.nonzero(feasible[i_w, i_d])[0]    # indices of all working t, smallest first
        if len(i_t) > 0:
            t_min[i_w, i_d] = t_list[i_t[0]]

# Mass of that thinnest lug for each (w, d). Thicker is always heavier, so t_min gives the lightest lug.
mass_min = mass(t_min, l_over_d * d_list[None, :], w_list[:, None], d_list[None, :], rho)    # [w, d]

# --- Optimum: lightest lug on the fixed width-to-hole ratio W/D = 3 ---
w_over_d = 3
on_ratio = np.isclose(w_list[:, None] / d_list[None, :], w_over_d)                           # [w, d]
mass_on_ratio = np.where(on_ratio, mass_min, np.nan)
if np.all(np.isnan(mass_on_ratio)):
    raise SystemExit(f"No design with W/D = {w_over_d} passes all checks: widen the design space "
                     "(t_list, w_list, d_list) or relax a limit / check the loads.")
i_w_opt, i_d_opt = np.unravel_index(np.nanargmin(mass_on_ratio), mass_min.shape)
w_opt = w_list[i_w_opt]
d_opt = d_list[i_d_opt]
t_opt = t_min[i_w_opt, i_d_opt]
e_opt = w_opt / 2
l_opt = l_over_d * d_opt
print(f"Optimum: w = {w_opt*1e3:.2f} mm, d = {d_opt*1e3:.2f} mm, t = {t_opt*1e3:.2f} mm, l = {l_opt*1e3:.2f} mm, "
      f"e = {e_opt*1e3:.2f} mm, mass = {mass_min[i_w_opt, i_d_opt]*1e3:.3f} g")

# Margin of safety per check at the optimum: MS = sigma_y / (SF * FF * sigma) - 1  (>= 0 is OK)
stresses_opt = {
    'Maximum tensile stress': sig_t_max(f_y, w_opt, d_opt, t_opt, kt_func(w_opt / d_opt)),
    'Shear out bearing':      sig_br_max(Ftu, d_opt, t_opt, kbru_func(e_opt / d_opt, d_opt / t_opt, t_opt)),
    'Bushing yield':          sig_cy_max(Fbry, d_opt, t_opt),
    'Bolt shear strength':    sig_ty_max(Fu, d_opt, t_opt, kbry_func(e_opt / d_opt, t_opt / d_opt)),
    'Bolt bending strength':  sig_tu_max(Ftu, d_opt, t_opt, ktu_func(w_opt, d_opt, e_opt)),
    'Root (von Mises)':       sig_von_mises(sig_bending_root(f_z, m_x, l_opt, w_opt, t_opt) + sig_axial_root(f_y, w_opt, t_opt),
                                            tau_shear_root(f_z, w_opt, t_opt)),
}
for name, sigma in stresses_opt.items():
    MS = sigma_y / (SF * FF * sigma) - 1
    print(f"  {name:24s} sigma = {sigma/1e6:7.1f} MPa   MS = {MS:6.2f}")
print(f"  root parts: bending = {sig_bending_root(f_z, m_x, l_opt, w_opt, t_opt)/1e6:.1f} MPa, "
      f"axial = {sig_axial_root(f_y, w_opt, t_opt)/1e6:.1f} MPa, shear = {tau_shear_root(f_z, w_opt, t_opt)/1e6:.1f} MPa")

# --- Design-space figure (sized for an A4 report text width, fonts embedded as TrueType) ---
# Sequential, perceptually uniform colour map: light = small value, dark = large value.
# Grey hatching = no thickness in t_list makes that (w, d) pass every check.
# Each grid point is drawn as one flat cell; infeasible cells are transparent so the hatching shows through.
hatch_grey = '#e3e3e3'
d_step, w_step = d_list[1] - d_list[0], w_list[1] - w_list[0]
cmap = mpl.colormaps['viridis_r'].with_extremes(bad=mpl.colors.to_rgba(hatch_grey, alpha=0))


def smooth_nan(a, sigma=1.5):
    """Gaussian smoothing (sigma in grid cells) that ignores NaN cells; NaN cells stay NaN."""
    x = np.arange(-int(3 * sigma), int(3 * sigma) + 1)
    kernel = np.exp(-0.5 * (x / sigma)**2)
    def blur(b):
        for axis in (0, 1):
            b = np.apply_along_axis(np.convolve, axis, b, kernel, mode='same')
        return b
    ok = np.isfinite(a)
    with np.errstate(invalid='ignore'):
        return np.where(ok, blur(np.where(ok, a, 0)) / blur(ok.astype(float)), np.nan)


outline = [pe.Stroke(linewidth=2.6, foreground='white'), pe.Normal()]  # keeps black marks readable on dark cells
no_design = f'No feasible design with t ≤ {t_list[-1]*1e3:.2f} mm'

fig_style = {
    'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8.5, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
    'legend.fontsize': 7.5, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'hatch.linewidth': 0.5, 'pdf.fonttype': 42, 'savefig.dpi': 400,
}
with plt.rc_context(fig_style):
    fig, (ax1, ax2) = plt.subplots(1, 2, sharey=True, figsize=(170 / 25.4, 78 / 25.4), layout='constrained')
    panels = [
        (ax1, t_min * 1e3,    '(a) Thinnest passing plate at each (d, w)', 'Minimum thickness t (mm)', f'{t_opt*1e3:.2f} mm'),
        (ax2, mass_min * 1e3, '(b) Lug mass at that thickness',            'Mass m (g)',
         f'{mass_min[i_w_opt, i_d_opt]*1e3:.2f} g'),
    ]
    for ax, val, title, cbar_label, opt_text in panels:
        ax.add_patch(Rectangle((0, 0), 1, 1, transform=ax.transAxes, facecolor=hatch_grey, edgecolor='#a6a6a6', linewidth=0,
                               hatch='////', zorder=0))
        im = ax.pcolormesh(d_list * 1e3, w_list * 1e3, val, shading='nearest', cmap=cmap, rasterized=True, zorder=1)
        fig.colorbar(im, ax=ax, label=cbar_label, aspect=25, pad=0.02)
        ax.axline((0, 0), slope=w_over_d, color='black', linestyle=(0, (4, 2)), linewidth=1.0,
                  path_effects=outline, zorder=3)
        ax.plot(d_opt * 1e3, w_opt * 1e3, marker='*', markersize=11, color='black', markeredgecolor='white',
                markeredgewidth=0.8, linestyle='none', zorder=4)
        ax.annotate(opt_text, (d_opt * 1e3, w_opt * 1e3), xytext=(7, -2), textcoords='offset points',
                    ha='left', va='top', fontsize=7.5, zorder=5,
                    bbox=dict(boxstyle='round,pad=0.2', facecolor='white', edgecolor='none', alpha=0.85))
        ax.set_xlim((d_list[0] - d_step / 2) * 1e3, (d_list[-1] + d_step / 2) * 1e3)   # outer cell edges
        ax.set_ylim((w_list[0] - w_step / 2) * 1e3, (w_list[-1] + w_step / 2) * 1e3)
        ax.set_xlabel('Hole diameter d (mm)')
        ax.set_title(title, loc='left')
    ax1.set_ylabel('Lug width w (mm)')

    ax1.text(23, 48, f't = {t_manuf*1e3:.2f} mm\n(manufacturing\nminimum)', ha='center', va='center', fontsize=7.5)

    # Iso-mass lines, drawn on a lightly smoothed copy of the mass: t only comes in 0.05 mm steps,
    # which otherwise makes the lines zig-zag where mass hardly changes with w.
    cs = ax2.contour(d_list * 1e3, w_list * 1e3, smooth_nan(mass_min * 1e3), levels=[7.5, 10, 15, 20, 25, 30],
                     colors='black', linewidths=0.5, alpha=0.75, zorder=2)
    ax2.clabel(cs, fmt='%g g', fontsize=6.5, inline_spacing=2)

    fig.legend(handles=[
        Line2D([], [], color='black', linestyle=(0, (4, 2)), linewidth=1.0, label=f'W/D = {w_over_d}'),
        Line2D([], [], color='black', marker='*', markersize=9, markeredgecolor='white', linestyle='none',
               label=f'Lightest lug on W/D = {w_over_d}'),
        Patch(facecolor='#e3e3e3', edgecolor='#a6a6a6', linewidth=0, hatch='////', label=no_design),
    ], loc='outside lower center', ncols=3, frameon=False)
    fig.savefig(Path(__file__).with_name('lug_design_space.pdf'))
plt.show()



###########################
#thermal calculations
##########################

#cases: hot is 1, cold is 2

#lug constants and fasteners
t_backplate = 0.002
A_i = e_opt * w_opt + 0.5 * (w_opt*0.5)**2 * 3.1416 + 3.1416 * (w_opt * 0.5) * t_opt * 0.5 - (d_opt /2 ) ** 2 *3.1416
A_e = e_opt * w_opt * 2 + 0.5 * (w_opt*0.5)**2 * 3.1416 * 2 + 3.1416 * (w_opt * 0.5) * t_opt - (d_opt /2 ) ** 2 *3.1416 *2 + w_opt * t_opt
L_j = t_backplate + 0.005
fastener_material = "Inconel"   # FILL IN: fastener material, shown in the thermal results table heading
A_sm = 2.07e-6          # [m^2] M2 tensile stress area (update if using another value)
E_b = 200e9             # [Pa] fastener Young's modulus (inconel)
phi = 0.32              #must be changed for each fastenr material
print("AI", A_i)
print("Ae", A_e)

#material constants, lug material is AL-7075
alpha_absorb = 0.15
epsilon_ir = 0.05
alpha_thermal_expansion_clamped_partsc = 23.4e-6
alpha_thermal_expansion_fastenerb = 13.0e-6
E_modulus_lug = 71.7e9


#Mercury constants, or just constants
J_s = [14000, 0]
J_a = [740, 0]
J_ir = [7960, 3]
sigma = 5.67 * 10 ** (-8)
power = 0
T = []

for i in range(2):
    T.append(
        (
            (alpha_absorb * J_s[i] * A_i + alpha_absorb * J_a[i] * A_i + epsilon_ir * J_ir[i] * A_i + power)
            / (epsilon_ir * sigma * A_e)
        ) ** (1 / 4)
    )

#temperature equilibrium / conduction
T_WP2_hot_bus = 318
T_WP2_cold_bus = 223
T_WP2_hot_solarpanel = 571
T_WP2_cold1_solarpanel = 463
T_WP2_cold2_eclipse_solarpanel = 75
T_ref = 15 + 273.15

temperature_differential = [T[0] - T_ref, T[1] - T_ref] #max hot to reference, min T to reference

#thermal strain
epsilon_expansion = [alpha_thermal_expansion_clamped_partsc * temperature_differential[0], alpha_thermal_expansion_clamped_partsc * temperature_differential[1]]

#themally induced loads
F_deltaT = []
F_deltaT_with_Lj = []

for i in range(2):
    f_th = (
        (alpha_thermal_expansion_clamped_partsc - alpha_thermal_expansion_fastenerb)
        * temperature_differential[i]
        * E_b
        * A_sm
        * (1 - phi)
    )
    F_deltaT.append(f_th)

# --- Thermal results summary ---
cases = ['Hot', 'Cold']    # index 0 = hot, 1 = cold (same order as J_s, J_a, J_ir)
title = f" Thermal analysis  (Al-7075 lug, {fastener_material} fasteners, T_ref = {T_ref:.2f} K)"
rule = max(64, len(title) + 1)    # dividing lines stretch to fit a long material name
print("\n" + "=" * rule)
print(title)
print("=" * rule)
print(f" {'Case':<6}{'T [K]':>10}{'T [C]':>10}{'dT [K]':>10}{'eps_free [-]':>15}{'F_dT [N]':>12}")
print("-" * rule)
for i in range(2):
    print(f" {cases[i]:<6}"
          f"{T[i]:>10.2f}"
          f"{T[i] - 273.15:>10.2f}"
          f"{temperature_differential[i]:>+10.2f}"
          f"{epsilon_expansion[i]:>+15.3e}"
          f"{F_deltaT[i]:>+12.2f}")
print("=" * rule)
