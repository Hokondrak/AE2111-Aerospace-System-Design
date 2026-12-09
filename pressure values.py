import numpy as np
import math
import matplotlib.pyplot as plt

# =====================================================================
# Thin-walled pressurised cylinder + caps: sweep over the radius R
# =====================================================================
# All functions below work on a single number OR on a numpy array of
# radii, so passing R_values (an array) gives one result per radius.


# ---- Cylinder ----

def hoop_stress(p, R, t):
    """Hoop (circumferential) stress [Pa] in a thin-walled cylinder."""
    return p * R / t

def axial_stress(p, R, t):
    """Axial (longitudinal) stress [Pa] in a closed thin-walled cylinder."""
    return p * R / (2 * t)

def von_mises_stress(p, R, t):
    """Von Mises equivalent stress [Pa] from the hoop and axial stresses (plane stress)."""
    sigma_h = hoop_stress(p, R, t)
    sigma_a = axial_stress(p, R, t)
    return np.sqrt(sigma_h**2 - sigma_h * sigma_a + sigma_a**2)

def thickness_von_mises(p, R, sigma_y, SF):
    """Cylinder wall thickness [m] for which sigma_vM = sigma_y / SF."""
    return np.sqrt(3) / 2 * p * R * SF / sigma_y

def weight(R, l, d, t):
    """Weight [kg] of the cylindrical shell (thin wall: area = 2*pi*R*l)."""
    return d * l * 2 * math.pi * R * t

def radial_expansion(p, R, t, E, nu, alpha=0.0, delta_T=0.0):
    """
    Radial growth [m] of the cylinder.
    Pressure:  hoop strain eps_h = (sigma_h - nu*sigma_a) / E   (Hooke, plane stress)
    Thermal:   eps_T = alpha * delta_T
    delta_R = R * (eps_h + eps_T)
    """
    eps_h = (hoop_stress(p, R, t) - nu * axial_stress(p, R, t)) / E
    eps_T = alpha * delta_T
    return R * (eps_h + eps_T)


# ---- Hemispherical caps ----

def von_mises_cap_hemispherical(p, R, t_cap):
    """
    Von Mises stress [Pa] in a hemispherical cap.
    Both in-plane stresses are equal: sigma_1 = sigma_2 = p*R / (2*t_cap),
    so sigma_vM = sqrt(s^2 - s*s + s^2) = s.
    """
    sigma = p * R / (2 * t_cap)
    return np.sqrt(sigma**2 - sigma * sigma + sigma**2)

def thickness_cap_hemispherical(p, R, sigma_y, SF):
    """Hemispherical cap thickness [m] so that sigma_vM = sigma_y / SF (= t_cyl / sqrt(3))."""
    return p * R * SF / (2 * sigma_y)

def weight_caps_hemispherical(R, d, t_cap):
    """Weight [kg] of TWO hemispherical caps (= one full sphere shell)."""
    return 2 * (d * 2 * math.pi * R**2 * t_cap)


# ---- Flat caps (circular plate under uniform pressure) ----

def von_mises_cap_flat(p, R, t_cap, nu, edge="simply_supported"):
    """
    Maximum von Mises stress [Pa] in a flat circular cap of radius R.

    edge = "simply_supported": max stress at the centre,
           sigma_r = sigma_t = 3(3+nu) p R^2 / (8 t^2)  -> sigma_vM = sigma_r
    edge = "clamped": max stress at the edge,
           sigma_r = 3 p R^2 / (4 t^2), sigma_t = nu * sigma_r
           -> sigma_vM = sigma_r * sqrt(1 - nu + nu^2)
    """
    if edge == "simply_supported":
        sigma_r = 3 * (3 + nu) * p * R**2 / (8 * t_cap**2)
        sigma_t = sigma_r
    elif edge == "clamped":
        sigma_r = 3 * p * R**2 / (4 * t_cap**2)
        sigma_t = nu * sigma_r
    else:
        raise ValueError("edge must be 'simply_supported' or 'clamped'")
    return np.sqrt(sigma_r**2 - sigma_r * sigma_t + sigma_t**2)

def thickness_cap_flat(p, R, sigma_y, SF, nu, edge="simply_supported"):
    """
    Flat cap thickness [m] so that the max von Mises stress = sigma_y / SF.

    simply supported: t = R * sqrt( 3(3+nu) p SF / (8 sigma_y) )
    clamped:          t = R * sqrt( 3 p SF sqrt(1 - nu + nu^2) / (4 sigma_y) )
    """
    if edge == "simply_supported":
        return R * np.sqrt(3 * (3 + nu) * p * SF / (8 * sigma_y))
    elif edge == "clamped":
        return R * np.sqrt(3 * p * SF * np.sqrt(1 - nu + nu**2) / (4 * sigma_y))
    else:
        raise ValueError("edge must be 'simply_supported' or 'clamped'")

def weight_caps_flat(R, d, t_cap):
    """Weight [kg] of TWO flat circular caps."""
    return 2 * (d * math.pi * R**2 * t_cap)


# =====================================================================
# Inputs
# =====================================================================
l = 3.5          # cylinder length [m] (kept fixed while R varies)
p = 5e5          # internal pressure [Pa]
SF = 1.5         # safety factor [-]
EDGE = "simply_supported"   # flat-cap edge condition: "simply_supported" or "clamped"

# Radius sweep around the available envelope radius.
# The tank must fit inside R_ENVELOPE, so the sweep stays just below it:
#   lower bound: R_ENVELOPE - CLEARANCE_MAX  (don't make the tank much smaller)
#   upper bound: R_ENVELOPE - CLEARANCE_MIN  (keep a gap for wall + expansion)
R_ENVELOPE    = 0.266   # available radius (space envelope) [m]
CLEARANCE_MAX = 0.05    # largest clearance considered -> R_MIN = 0.216 m [m]
CLEARANCE_MIN = 0.005   # smallest clearance considered -> R_MAX = 0.261 m [m]
N_R = 51                # number of radius values (51 -> steps of 0.9 mm) [-]

R_MIN = R_ENVELOPE - CLEARANCE_MAX
R_MAX = R_ENVELOPE - CLEARANCE_MIN
R_values = np.linspace(R_MIN, R_MAX, N_R)

# Temperature change for thermal expansion check [K] (0 = pressure only)
DELTA_T = 0.0

# Optional minimum manufacturable wall thickness [m].
# 0.0 = pure stress sizing (sigma_vM is then exactly sigma_y/SF for every R).
# Set e.g. 0.5e-3 to see the stress drop below the allowable where the
# minimum gauge governs instead of the stress.
T_MIN = 0.0

# E = Young's modulus [Pa], alpha = thermal expansion coefficient [1/K]
materials = {
    "Al 2219-T87": {"sigma_y": 393e6, "d": 2800, "nu": 0.33, "E": 73.1e9,  "alpha": 22.3e-6},
    "Ti 6Al-4V":   {"sigma_y": 828e6, "d": 4430, "nu": 0.34, "E": 113.8e9, "alpha": 8.6e-6},
}


# =====================================================================
# Sweep: thickness, stress and weight for every radius
# =====================================================================
results = {}

for name, m in materials.items():
    sigma_y, d, nu, E, alpha = m["sigma_y"], m["d"], m["nu"], m["E"], m["alpha"]

    # Step 1: thicknesses from stress sizing, then apply the minimum gauge
    t_cyl  = np.maximum(thickness_von_mises(p, R_values, sigma_y, SF), T_MIN)
    t_hemi = np.maximum(thickness_cap_hemispherical(p, R_values, sigma_y, SF), T_MIN)
    t_flat = np.maximum(thickness_cap_flat(p, R_values, sigma_y, SF, nu, EDGE), T_MIN)

    # Step 2: von Mises stress at each radius with the thickness actually used
    s_cyl  = von_mises_stress(p, R_values, t_cyl)
    s_hemi = von_mises_cap_hemispherical(p, R_values, t_hemi)
    s_flat = von_mises_cap_flat(p, R_values, t_flat, nu, EDGE)

    # Step 3: weights
    w_cyl  = weight(R_values, l, d, t_cyl)
    w_hemi = weight_caps_hemispherical(R_values, d, t_hemi)
    w_flat = weight_caps_flat(R_values, d, t_flat)

    # Step 4: radial expansion and the gap left to the envelope.
    # R is taken as the inner radius, so the outer surface sits at R + t.
    dR  = radial_expansion(p, R_values, t_cyl, E, nu, alpha, DELTA_T)
    gap = R_ENVELOPE - (R_values + t_cyl + dR)

    results[name] = {
        "dR": dR, "gap": gap,
        "t_cyl": t_cyl, "t_hemi": t_hemi, "t_flat": t_flat,
        "s_cyl": s_cyl, "s_hemi": s_hemi, "s_flat": s_flat,
        "w_cyl": w_cyl, "w_hemi": w_hemi, "w_flat": w_flat,
        "sigma_allow": sigma_y / SF,
    }


# =====================================================================
# Print a table (every 5th radius, plus the last one)
# =====================================================================
idx = list(range(0, N_R, 5))
if idx[-1] != N_R - 1:
    idx.append(N_R - 1)

print(f"Envelope radius = {R_ENVELOPE} m, sweep R = {R_MIN:.3f} ... {R_MAX:.3f} m, "
      f"delta_T = {DELTA_T} K")

for name, r in results.items():
    print(f"\n===== {name}   (sigma_allow = {r['sigma_allow']/1e6:.1f} MPa, "
          f"l = {l} m, flat caps {EDGE}) =====")
    print(f"{'R [m]':>7} | {'t_cyl':>7} {'vM_cyl':>7} {'dR':>7} {'gap':>7} | "
          f"{'W_cyl':>7} {'W_tot_h':>8} {'W_tot_f':>8}")
    print(f"{'':>7} | {'[mm]':>7} {'[MPa]':>7} {'[mm]':>7} {'[mm]':>7} | "
          f"{'[kg]':>7} {'[kg]':>8} {'[kg]':>8}")
    print("-" * 72)
    for i in idx:
        print(f"{R_values[i]:7.4f} | "
              f"{r['t_cyl'][i]*1e3:7.3f} {r['s_cyl'][i]/1e6:7.1f} "
              f"{r['dR'][i]*1e3:7.3f} {r['gap'][i]*1e3:7.2f} | "
              f"{r['w_cyl'][i]:7.3f} {r['w_cyl'][i] + r['w_hemi'][i]:8.3f} "
              f"{r['w_cyl'][i] + r['w_flat'][i]:8.3f}")
    if np.any(r["gap"] < 0):
        print(f"WARNING: {name} does not fit the envelope for "
              f"R > {R_values[r['gap'] >= 0].max():.4f} m")

print("\ndR = radial expansion, gap = R_envelope - (R + t + dR)")
print("W_tot_h = cylinder + hemispherical caps,  W_tot_f = cylinder + flat caps")


# =====================================================================
# Plots: (1) cylinder + hemi cap thickness, (2) flat cap thickness,
#        (3) weight -- all vs R
# =====================================================================
# Colour = material, line style = component
colors = {"Al 2219-T87": "#257de0", "Ti 6Al-4V": "#f47230"}

fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(18, 6.5))

# ---- Graph 1: thickness of cylinder wall and hemispherical caps ----
for name, r in results.items():
    c = colors[name]
    ax1.plot(R_values, r["t_cyl"] * 1e3,  color=c, ls="-",  lw=2, label=f"{name} - cylinder")
    ax1.plot(R_values, r["t_hemi"] * 1e3, color=c, ls="--", lw=2, label=f"{name} - hemispherical caps")
ax1.set_ylabel("Wall thickness t [mm]")
ax1.set_title("Thickness: cylinder & hemispherical caps")

# ---- Graph 2: thickness of flat caps ----
for name, r in results.items():
    c = colors[name]
    ax2.plot(R_values, r["t_flat"] * 1e3, color=c, ls=":", lw=2, label=f"{name} - flat caps")
ax2.set_ylabel("Cap thickness t [mm]")
ax2.set_title(f"Thickness: flat caps ({EDGE.replace('_', ' ')})")

# ---- Graph 3: weight ----
for name, r in results.items():
    c = colors[name]
    ax3.plot(R_values, r["w_cyl"],               color=c, ls="-",  lw=2, label=f"{name} - cylinder only")
    ax3.plot(R_values, r["w_cyl"] + r["w_hemi"], color=c, ls="--", lw=2, label=f"{name} - cylinder + hemi caps")
    ax3.plot(R_values, r["w_cyl"] + r["w_flat"], color=c, ls=":",  lw=2, label=f"{name} - cylinder + flat caps")
ax3.set_ylabel("Weight [kg]")
ax3.set_title(f"Structural weight (l = {l} m)")

# ---- Common formatting for all three graphs ----
for ax in (ax1, ax2, ax3):
    ax.set_xlabel("Cylinder radius R [m]")
    ax.set_xlim(R_MIN, R_ENVELOPE)
    ax.set_ylim(bottom=0)
    ax.grid(True, color="#e7e7e7", lw=0.8)
    ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.14),
              ncol=2, frameon=False)
    # grey band = minimum clearance kept free, dashed line = envelope
    ax.axvspan(R_MAX, R_ENVELOPE, color="#c2c2c2", alpha=0.35, lw=0)
    ax.axvline(R_ENVELOPE, color="#666666", lw=1, ls="--")
    ax.text(R_ENVELOPE, 1.01, "envelope", transform=ax.get_xaxis_transform(),
            ha="right", va="bottom", fontsize=8, color="#666666")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)

fig.suptitle(f"Pressurised cylinder, p = {p/1e5:.0f} bar, SF = {SF}", fontsize=12)
fig.tight_layout()
fig.savefig("cylinder_radius_sweep.png", dpi=150)
plt.show()