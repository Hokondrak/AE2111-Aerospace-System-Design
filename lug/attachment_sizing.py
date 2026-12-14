from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

# =====================================================================================
# L-bracket attachment: transverse panel  ->  main cylindrical shell  (Figure 5.4)
# =====================================================================================
# Axes (same as the bracket sketch):
#   x : along the bracket width (tangential to the shell)
#   y : normal to the vertical flange (radial), i.e. along the horizontal flange
#   z : along the cylinder axis, normal to the horizontal flange
#
# Horizontal flange: 2 fasteners into the transverse panel, bolt axis = z
#     loads from the panel   Fx, Fy -> in-plane  -> bushing yield
#                            Fz     -> axial     -> pull-through
# Vertical flange:   2 fasteners into the shell wall, bolt axis = y
#     loads into the shell   Bx, Bz -> in-plane  -> bushing yield
#                            By     -> axial     -> pull-through
#
# Geometry (outer dimensions, measured from the heel = outer corner of the L):
#   w    bracket width (same for both flanges)            design variable
#   L_h  length of the horizontal flange                  design variable
#   L_v  height of the vertical flange                    design variable
#   t    thickness (same for both flanges)                design variable
#   bolt standard metric size -> hole D, head D_fo, A_s   design variable
#   e   = e_over_d * D   edge distance from the free edge and from the side edges
#   p   = w - 2 e        pitch between the two bolts of one flange
#   a_h = L_h - e        heel -> bolt in the horizontal flange
#   a_v = L_v - e        heel -> bolt in the vertical flange
# =====================================================================================

###Inputs
g = 9.81

#Loads on ONE bracket (Figure 5.4): F = m_panel * a / n_att,  then  B = F + m_a * a
m_panel = 70.152      # [kg] FILL IN: transverse panel + components + fasteners + share of closing panels
n_att   = 4         # [-]  FILL IN: number of L-brackets that carry this panel
a_x = 2 * g         # [m/s^2] FILL IN: lateral launch acceleration
a_y = 2 * g         # [m/s^2] FILL IN: lateral launch acceleration
a_z = 6 * g         # [m/s^2] FILL IN: axial launch acceleration

# Magnitudes are used everywhere (worst case: every contribution adds up)
F_x = abs(m_panel * a_x / n_att)
F_y = abs(m_panel * a_y / n_att)
F_z = abs(m_panel * a_z / n_att)

#material (bracket)
sigma_y = 500e6     # [Pa] yield, aluminium 7075-T6
rho = 2810          # [kg/m^3] aluminium 7075-T6

#safety
SF = 1.5            # safety factor
FF = 1.15           # fitting factor

#limits (fit / manufacturing)
d_bolt_min   = 3.2e-3   # [m] smallest hole: clearance hole for an M3 bolt
gap_min      = 2e-3     # [m] smallest gap between a bolt head and the inner face of the other flange
t_manuf      = 2e-3     # [m] thinnest plate that can be manufactured
e_over_d     = 2.0      # [-] edge distance / hole diameter (2D also keeps shear-out away, now that it is not checked)
p_over_d_min = 3.0      # [-] smallest pitch / hole diameter between the two bolts of one flange

#Fasteners: ISO 4762 socket head cap screws in ISO 273 fine clearance holes
#        name:  (hole D = D_fi [m], head D_fo [m], tensile stress area A_s [m^2], not used here)
BOLTS = {
    'M2':   (2.2e-3,  3.8e-3,  2.07e-6),
    'M2.5': (2.7e-3,  4.5e-3,  3.39e-6),
    'M3':   (3.2e-3,  5.5e-3,  5.03e-6),
    'M4':   (4.3e-3,  7.0e-3,  8.78e-6),
    'M5':   (5.3e-3,  8.5e-3, 14.2e-6),
    'M6':   (6.4e-3, 10.0e-3, 20.1e-6),
    'M8':   (8.4e-3, 13.0e-3, 36.6e-6),
}


#Areas
def bearing_area(d, t):  #Abr
    return d * t


#Bracket mass: two w x t flanges sharing the corner, minus the 4 bolt holes
def bracket_mass(w, L_h, L_v, t, d):
    return rho * t * (w * L_h + w * (L_v - t) - 4 * np.pi * (d / 2)**2)


#Fastener loads. Each bolt group is checked as if it alone reacts the moment of the
#loads that enter at the other flange, with the bracket tipping about the heel (prying).
#This is conservative: the moment is counted on both sides.
def fastener_loads(Fx, Fy, Fz, Bx, By, Bz, a_h, a_v, p):
    # horizontal flange, bolt axis z
    N_h = Fz + By * a_v / a_h            # total axial load on the 2 panel-side bolts
    P_h = N_h / 2 + Bx * a_v / p         # axial load on the worst panel-side bolt (+ couple from Bx)
    V_h = np.hypot(Fx, Fy) / 2           # in-plane load per panel-side bolt
    # vertical flange, bolt axis y
    N_v = By + Fz * a_h / a_v            # total axial load on the 2 wall-side bolts
    P_v = N_v / 2 + Fx * a_h / p         # axial load on the worst wall-side bolt (+ couple from Fx)
    V_v = np.hypot(Bx, Bz) / 2           # in-plane load per wall-side bolt
    return N_h, P_h, V_h, N_v, P_v, V_v


#failure formulas hole
def sig_cy_max(Fbry, d, t):  #Bushing Yield
    return Fbry / (1.85 * bearing_area(d, t))

def sig_von_mises(sigma, tau):  #Equivalent stress from a normal and a shear stress
    return np.sqrt(sigma**2 + 3 * tau**2)

def sig_pull_through(P, D_fo, D_fi, t):  #Pull-through of the fastener head (as in WP4)
    sigma = P / (np.pi / 4 * (D_fo**2 - D_fi**2))   # compression under the head
    tau   = P / (np.pi * D_fo * t)                  # shear on the cylinder of plate around the head
    return sig_von_mises(sigma, tau)


#failure formulas root (the bend; each flange is a cantilever from the inner face of the other flange)
def sig_bending_root(M_out, M_in, w, t):  #Out-of-plane + in-plane bending, peak at a corner of the section
    I_out = w * t**3 / 12                 # bending about the plate's own axis (thin direction)
    I_in  = t * w**3 / 12                 # bending in the plane of the flange
    return M_out * (t / 2) / I_out + M_in * (w / 2) / I_in

def sig_axial_root(F, w, t):  #Axial stress at the root from the load along the flange
    return F / (w * t)

def tau_shear_root(V, w, t):  #Peak transverse shear stress at the root
    return 1.5 * V / (w * t)


#Everything for one bolt size: loads, stresses and geometric limits.
#Works on scalars and on (broadcast) numpy grids.
def evaluate(w, L_h, L_v, t, bolt):
    d, D_fo, _ = BOLTS[bolt]
    e   = e_over_d * d
    p   = w - 2 * e
    a_h = L_h - e
    a_v = L_v - e

    m_a = bracket_mass(w, L_h, L_v, t, d)
    B_x = F_x + m_a * abs(a_x)            # B = F + m_a a  (bracket's own inertia on top)
    B_y = F_y + m_a * abs(a_y)
    B_z = F_z + m_a * abs(a_z)

    N_h, P_h, V_h, N_v, P_v, V_v = fastener_loads(F_x, F_y, F_z, B_x, B_y, B_z, a_h, a_v, p)

    stresses = {
        'Bushing yield, panel side': sig_cy_max(V_h, d, t),
        'Bushing yield, wall side':  sig_cy_max(V_v, d, t),
        'Pull-through, panel side':  sig_pull_through(P_h, D_fo, d, t),
        'Pull-through, wall side':   sig_pull_through(P_v, D_fo, d, t),
        'Root horizontal (v.M.)':    sig_von_mises(sig_bending_root(N_h * (a_h - t), F_x * (a_h - t), w, t)
                                                   + sig_axial_root(F_y, w, t),
                                                   tau_shear_root(np.hypot(N_h, F_x), w, t)),
        'Root vertical (v.M.)':      sig_von_mises(sig_bending_root(N_v * (a_v - t), B_x * (a_v - t), w, t)
                                                   + sig_axial_root(B_z, w, t),
                                                   tau_shear_root(np.hypot(N_v, B_x), w, t)),
    }

    # p >= p_min keeps the two bolts apart (with e = 2D on both sides, w >= 2e + p_min)
    # a - t - D_fo/2 >= gap_min keeps each bolt head clear of the inner face of the other flange
    geom_ok = ((p >= p_over_d_min * d)
               & (a_h - t - D_fo / 2 >= gap_min)
               & (a_v - t - D_fo / 2 >= gap_min)
               & (t >= t_manuf)
               & (d >= d_bolt_min))

    info = dict(m_a=m_a, B_x=B_x, B_y=B_y, B_z=B_z, N_h=N_h, P_h=P_h, V_h=V_h, N_v=N_v, P_v=P_v, V_v=V_v,
                e=e, p=p, a_h=a_h, a_v=a_v)
    return stresses, geom_ok, info


#design space:

# All in metres.
t_list  = np.arange(1.0e-3, 5.0e-3 + 1e-9, 0.1e-3)   # thickness               1 - 5 mm,  step 0.1 mm
w_list  = np.arange(10e-3, 60e-3 + 1e-9, 1e-3)       # width                  10 - 60 mm, step 1 mm
Lh_list = np.arange(5e-3, 40e-3 + 1e-9, 1e-3)        # horizontal flange       5 - 40 mm, step 1 mm
Lv_list = np.arange(5e-3, 40e-3 + 1e-9, 1e-3)        # vertical flange         5 - 40 mm, step 1 mm

# Grid over (w, L_h, L_v, t); one grid per bolt size. Indexing is [i_w, i_Lh, i_Lv, i_t].
W, LH, LV, TK = np.meshgrid(w_list, Lh_list, Lv_list, t_list, indexing='ij', sparse=True)

# --- Feasibility: every stress x SF x FF must stay below yield ---
k = SF * FF
results = {}
for bolt, (d, D_fo, _) in BOLTS.items():
    if d < d_bolt_min:
        continue
    with np.errstate(divide='ignore', invalid='ignore'):
        stresses, geom_ok, _ = evaluate(W, LH, LV, TK, bolt)
        feasible = geom_ok
        for sigma in stresses.values():
            feasible = feasible & (k * sigma < sigma_y)

    # smallest t that passes, for each (w, L_h, L_v). Thicker is always heavier, so t_min gives the lightest bracket.
    has_t = feasible.any(axis=3)
    t_min = np.where(has_t, t_list[feasible.argmax(axis=3)], np.nan)                       # [w, Lh, Lv]
    mass_min = bracket_mass(w_list[:, None, None], Lh_list[None, :, None], Lv_list[None, None, :], t_min, d)

    if np.all(np.isnan(mass_min)):
        results[bolt] = None
        continue
    i_w, i_h, i_v = np.unravel_index(np.nanargmin(mass_min), mass_min.shape)
    results[bolt] = dict(t_min=t_min, mass_min=mass_min, i_w=i_w, i_h=i_h, i_v=i_v,
                         w=w_list[i_w], L_h=Lh_list[i_h], L_v=Lv_list[i_v], t=t_min[i_w, i_h, i_v],
                         mass=mass_min[i_w, i_h, i_v])

print(f"Loads per bracket: Fx = {F_x:.1f} N, Fy = {F_y:.1f} N, Fz = {F_z:.1f} N")
print("\nLightest bracket per bolt size")
print(f" {'Bolt':<6}{'w [mm]':>9}{'L_h [mm]':>10}{'L_v [mm]':>10}{'t [mm]':>9}{'mass [g]':>10}")
for bolt, r in results.items():
    if r is None:
        print(f" {bolt:<6}   no feasible design in the design space")
    else:
        print(f" {bolt:<6}{r['w']*1e3:>9.1f}{r['L_h']*1e3:>10.1f}{r['L_v']*1e3:>10.1f}{r['t']*1e3:>9.2f}"
              f"{r['mass']*1e3:>10.3f}")

ok = {b: r for b, r in results.items() if r is not None}
if not ok:
    raise SystemExit("No bolt size gives a feasible bracket: widen the design space "
                     "(t_list, w_list, Lh_list, Lv_list) or relax a limit / check the loads.")

# --- Optimum: lightest bracket over all bolt sizes ---
bolt_opt = min(ok, key=lambda b: ok[b]['mass'])
opt = ok[bolt_opt]
w_opt, Lh_opt, Lv_opt, t_opt = opt['w'], opt['L_h'], opt['L_v'], opt['t']
stresses_opt, _, info = evaluate(w_opt, Lh_opt, Lv_opt, t_opt, bolt_opt)

print(f"\nOptimum: {bolt_opt} bolts, w = {w_opt*1e3:.1f} mm, L_h = {Lh_opt*1e3:.1f} mm, L_v = {Lv_opt*1e3:.1f} mm, "
      f"t = {t_opt*1e3:.2f} mm, mass = {opt['mass']*1e3:.3f} g")
print(f"  e = {info['e']*1e3:.1f} mm, pitch p = {info['p']*1e3:.1f} mm, "
      f"a_h = {info['a_h']*1e3:.1f} mm, a_v = {info['a_v']*1e3:.1f} mm")
print(f"  B per bracket: Bx = {info['B_x']:.1f} N, By = {info['B_y']:.1f} N, Bz = {info['B_z']:.1f} N")
print(f"  Panel-side bolt: axial P = {info['P_h']:.1f} N, in-plane V = {info['V_h']:.1f} N")
print(f"  Wall-side bolt:  axial P = {info['P_v']:.1f} N, in-plane V = {info['V_v']:.1f} N")

# Margin of safety per check at the optimum: MS = sigma_y / (SF * FF * sigma) - 1  (>= 0 is OK)
for name, sigma in stresses_opt.items():
    MS = sigma_y / (SF * FF * sigma) - 1
    print(f"  {name:28s} sigma = {sigma/1e6:7.1f} MPa   MS = {MS:6.2f}")

# --- Design-space figure (sized for an A4 report text width, fonts embedded as TrueType) ---
# Both panels are a slice through the optimum: optimum bolt size and optimum width, over (L_h, L_v).
# Sequential, perceptually uniform colour map: light = small value, dark = large value.
# Grey hatching = no thickness in t_list makes that (L_h, L_v) pass every check.
hatch_grey = '#e3e3e3'
h_step, v_step = Lh_list[1] - Lh_list[0], Lv_list[1] - Lv_list[0]
cmap = mpl.colormaps['viridis_r'].with_extremes(bad=mpl.colors.to_rgba(hatch_grey, alpha=0))


def smooth_nan(a, sigma=1.5):
    """Gaussian smoothing (sigma in grid cells) that ignores NaN cells; NaN cells stay NaN."""
    x = np.arange(-int(3 * sigma), int(3 * sigma) + 1)
    kernel = np.exp(-0.5 * (x / sigma)**2)
    def blur(b):
        for axis in (0, 1):
            b = np.apply_along_axis(np.convolve, axis, b, kernel, mode='same')
        return b
    finite = np.isfinite(a)
    with np.errstate(invalid='ignore'):
        return np.where(finite, blur(np.where(finite, a, 0)) / blur(finite.astype(float)), np.nan)


outline = [pe.Stroke(linewidth=2.6, foreground='white'), pe.Normal()]  # keeps black marks readable on dark cells
no_design = f'No feasible design with t ≤ {t_list[-1]*1e3:.1f} mm (bolt clearance or stress)'
t_slice    = opt['t_min'][opt['i_w']].T * 1e3        # [Lv, Lh] for pcolormesh (rows = y axis)
mass_slice = opt['mass_min'][opt['i_w']].T * 1e3

fig_style = {
    'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8.5, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
    'legend.fontsize': 7.5, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'hatch.linewidth': 0.5, 'pdf.fonttype': 42, 'savefig.dpi': 400,
}
with plt.rc_context(fig_style):
    fig, (ax1, ax2) = plt.subplots(1, 2, sharey=True, figsize=(170 / 25.4, 80 / 25.4), layout='constrained')
    panels = [
        (ax1, t_slice,    '(a) Thinnest passing plate at each (L_h, L_v)', 'Minimum thickness t (mm)',
         f'{t_opt*1e3:.2f} mm'),
        (ax2, mass_slice, '(b) Bracket mass at that thickness',            'Mass m (g)',
         f'{opt["mass"]*1e3:.2f} g'),
    ]
    for ax, val, title, cbar_label, opt_text in panels:
        ax.add_patch(Rectangle((0, 0), 1, 1, transform=ax.transAxes, facecolor=hatch_grey, edgecolor='#a6a6a6',
                               linewidth=0, hatch='////', zorder=0))
        im = ax.pcolormesh(Lh_list * 1e3, Lv_list * 1e3, val, shading='nearest', cmap=cmap, rasterized=True, zorder=1)
        fig.colorbar(im, ax=ax, label=cbar_label, aspect=25, pad=0.02)
        ax.plot(Lh_opt * 1e3, Lv_opt * 1e3, marker='*', markersize=11, color='black', markeredgecolor='white',
                markeredgewidth=0.8, linestyle='none', zorder=4)
        ax.annotate(opt_text, (Lh_opt * 1e3, Lv_opt * 1e3), xytext=(7, -2), textcoords='offset points',
                    ha='left', va='top', fontsize=7.5, zorder=5,
                    bbox=dict(boxstyle='round,pad=0.2', facecolor='white', edgecolor='none', alpha=0.85))
        ax.set_xlim((Lh_list[0] - h_step / 2) * 1e3, (Lh_list[-1] + h_step / 2) * 1e3)   # outer cell edges
        ax.set_ylim((Lv_list[0] - v_step / 2) * 1e3, (Lv_list[-1] + v_step / 2) * 1e3)
        ax.set_xlabel('Horizontal flange length $L_h$ (mm)')
        ax.set_title(title, loc='left')
    ax1.set_ylabel('Vertical flange height $L_v$ (mm)')

    # Iso-mass lines, drawn on a lightly smoothed copy of the mass: t only comes in 0.1 mm steps,
    # which otherwise makes the lines zig-zag.
    if np.sum(np.isfinite(mass_slice)) > 4:
        cs = ax2.contour(Lh_list * 1e3, Lv_list * 1e3, smooth_nan(mass_slice), levels=6,
                         colors='black', linewidths=0.5, alpha=0.75, zorder=2)
        ax2.clabel(cs, fmt='%.1f g', fontsize=6.5, inline_spacing=2)

    fig.legend(handles=[
        Line2D([], [], color='black', marker='*', markersize=9, markeredgecolor='white', linestyle='none',
               label=f'Lightest bracket ({bolt_opt}, w = {w_opt*1e3:.0f} mm)'),
        Patch(facecolor=hatch_grey, edgecolor='#a6a6a6', linewidth=0, hatch='////', label=no_design),
    ], loc='outside lower center', ncols=2, frameon=False)
    fig.savefig(Path(__file__).with_name('l_bracket_design_space.pdf'))
plt.show()