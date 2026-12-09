"""Appendix figures: design space of the toroidal tanks + internal structural cylinder, one per material.

Imports shell.py, which runs the optimisation once for every material, and reuses its sizing equations,
requirements, mesh and results unchanged. For each material, every evaluated configuration is then
aggregated into small 2-D arrays, one major radius R at a time (~2 M configurations, ~20 MB per array):

    (a) R vs r       share of the (t, t_skin) combinations that pass every requirement
    (b) R vs R_skin  lightest passing tanks + shell mass in each bin
    (c) R vs mass    lightest passing design at each R, split into tanks and shell

All figures share their colour scales and axis limits, so the materials can be compared directly.

Run:  python WP5_shell/plot.py  ->  WP5_shell/design_space_overview_<material>.{pdf,png} for every material,
      and one LaTeX caption per material on stdout.
"""
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import shell as opt  # noqa: E402  (runs the optimisation in shell.py for every material; its results are reused)

R_SKIN_BIN = 0.01  # [m] bin width of the cylinder radius R_skin in (b)
NEAR = 1.05        # mass level, relative to the minimum, shaded in (c)


# ------------------------------------------------------------------------------------------------
# Aggregation of the full mesh
# ------------------------------------------------------------------------------------------------
def lattice_step(values):
    """Step of an evenly spaced mesh axis (checks that it is evenly spaced)."""
    steps = np.diff(values)
    assert np.allclose(steps, steps[0], rtol=1e-9, atol=0), "mesh axis is not evenly spaced"
    return steps[0]


def aggregate(mat):
    """One pass over the full shell.py mesh for one material; returns every array its figure needs."""
    R_rng, r_rng, t_rng, ts_rng = opt.R_range, opt.r_range, opt.t_range, opt.t_skin_range
    nR, nr, nt, nts = R_rng.size, r_rng.size, t_rng.size, ts_rng.size

    # R_skin = R - r - t lies on a lattice with the spacing of t, so it is binned through integer
    # lattice indices (no floating-point ties at bin edges): R_skin = Rs0 + dt * (kR i - kr j - k + const)
    dt = lattice_step(t_rng)
    kR, kr = lattice_step(R_rng) / dt, lattice_step(r_rng) / dt
    assert np.isclose(kR, round(kR)) and np.isclose(kr, round(kr)), "R, r steps not multiples of t step"
    kR, kr = int(round(kR)), int(round(kr))
    Rs0 = R_rng[0] - r_rng[-1] - t_rng[-1]
    n_lattice = kR * (nR - 1) + kr * (nr - 1) + (nt - 1) + 1
    per_bin = int(round(R_SKIN_BIN / dt))
    n_bins = -(-n_lattice // per_bin)
    Rs_edges = Rs0 - dt / 2 + per_bin * dt * np.arange(n_bins + 1)
    j_idx, k_idx = np.arange(nr)[:, None], np.arange(nt)[None, :]

    out = dict(
        R=R_rng, r=r_rng, Rs_edges=Rs_edges,
        n_pass=np.zeros((nR, nr), np.int64),          # (a) passing (t, t_skin) combinations per (R, r)
        best_m=np.full((nR, nr), np.inf),             # lightest passing mass per (R, r)
        Rs_min_m=np.full((nR, n_bins), np.inf),       # (b) lightest passing mass per (R, R_skin bin)
        Rs_n_eval=np.zeros((nR, n_bins), np.int64),   # (b) evaluated configurations per bin
        path=np.full((nR, 7), np.nan),                # (c) lightest design per R: r t t_skin m m_tank m_shell R_skin
    )
    r3, t3, ts3 = r_rng[:, None, None], t_rng[None, :, None], ts_rng[None, None, :]
    for i, R in enumerate(R_rng):
        _, passes, mass = opt.evaluate_designs(R, r3, t3, ts3, mat)
        out["n_pass"][i] = passes.sum(axis=(1, 2))

        # lightest passing t_skin for every (r, t); R_skin does not depend on t_skin
        mass_ok = np.where(passes, mass, np.inf)
        l_best = mass_ok.argmin(axis=2)
        m_rt = np.take_along_axis(mass_ok, l_best[..., None], axis=2)[..., 0]
        out["best_m"][i] = m_rt.min(axis=1)

        jb, kb = np.unravel_index(np.argmin(m_rt), m_rt.shape)
        if np.isfinite(m_rt[jb, kb]):
            r_b, t_b, ts_b = r_rng[jb], t_rng[kb], ts_rng[l_best[jb, kb]]
            out["path"][i] = (r_b, t_b, ts_b, m_rt[jb, kb], opt.mass_tanks(R, r_b, t_b, mat.rho),
                              opt.mass_shell(R, r_b, t_b, ts_b, mat.rho), opt.shell_geometry(R, r_b, t_b)[0])

        Rs_bin = ((kR * i - kr * j_idx - k_idx + kr * (nr - 1) + (nt - 1)) // per_bin).ravel()
        np.minimum.at(out["Rs_min_m"][i], Rs_bin, m_rt.ravel())
        out["Rs_n_eval"][i] = np.bincount(Rs_bin, minlength=n_bins) * nts

    out["n_total"] = nR * nr * nt * nts
    out["n_per_cell"] = nt * nts
    return out


def summarise(a, res):
    """Optimum and near-optimal R range; checks them against shell.py's own result for the material (res)."""
    i, j = np.unravel_index(np.argmin(a["best_m"]), a["best_m"].shape)
    r_b, t_b, ts_b, m_b, m_tank, m_shell, Rs_b = a["path"][i]
    s = dict(R=a["R"][i], r=r_b, t=t_b, t_skin=ts_b, m=a["best_m"][i, j], m_tank=m_tank, m_shell=m_shell,
             R_skin=Rs_b, L=opt.shell_geometry(a["R"][i], r_b, t_b)[1],
             n_pass=int(a["n_pass"].sum()), n_total=int(a["n_total"]))

    for name, ours, theirs in [("R", s["R"], res.R_best), ("r", s["r"], res.r_best), ("t", s["t"], res.t_best),
                               ("t_skin", s["t_skin"], res.t_skin_best), ("mass", s["m"], res.m_best),
                               ("tank mass", s["m_tank"], res.m_tanks_best),
                               ("shell mass", s["m_shell"], res.m_shell_best)]:
        assert np.isclose(ours, theirs, rtol=1e-12, atol=0), f"{name}: plot {ours} != shell.py {theirs}"
    assert s["n_pass"] == res.n_pass_all, "passing-design count differs from shell.py"
    assert np.array_equal(a["best_m"], res.best_mass), "lightest mass per (R, r) differs from shell.py"

    # contiguous runs of R whose lightest design is within NEAR of the minimum
    ok = np.r_[False, a["path"][:, 3] <= NEAR * s["m"], False]
    starts, ends = np.flatnonzero(~ok[:-1] & ok[1:]), np.flatnonzero(ok[:-1] & ~ok[1:]) - 1
    s["R_runs"] = [(a["R"][b], a["R"][e]) for b, e in zip(starts, ends)]
    return s


def shared_scales(aggs, sums):
    """Colour scales and axis limits common to every material's figure, so the figures compare directly."""
    share_max = 100 * max((a["n_pass"] / a["n_per_cell"]).max() for a in aggs)
    m_bins = np.concatenate([a["Rs_min_m"][np.isfinite(a["Rs_min_m"])] for a in aggs])
    m_path = max(np.nanmax(a["path"][:, 3]) for a in aggs)
    Rs_top = max(a["Rs_edges"][np.flatnonzero(a["Rs_n_eval"].any(axis=0))[-1] + 1] for a in aggs)
    return dict(
        share_max=10 * np.ceil(share_max / 10),   # (a) top of the feasible-share scale [%]
        m_lo=min(s["m"] for s in sums),           # (b) bottom of the mass scale: lightest design of all [kg]
        m_hi=m_bins.max(),                        # (b) top of the mass scale [kg]
        mass_max=50 * np.ceil(1.1 * m_path / 50), # (c) top of the mass axis, with room for the label [kg]
        Rs_top=0.05 * np.ceil(Rs_top / 0.05),     # (b) top of the R_skin axis [m]
    )


def slug(name):
    """File-name form of a material name, e.g. 'Titanium 6Al-4V' -> 'titanium_6al_4v'."""
    return re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_")


# ------------------------------------------------------------------------------------------------
# Figure
# ------------------------------------------------------------------------------------------------
MM = 1 / 25.4                                             # [in / mm]
INK, INK_2 = "#191919", "#5c5c5c"                         # primary / secondary ink
C_TANK, C_SHELL, C_OPT = "#257de0", "#00a888", "#dc3c3d"  # validated: CVD-safe, >= 3:1 on white
C_INFEAS = "#e3e3e3"                                      # evaluated, no passing configuration
MASS_TICKS = [100, 150, 200, 300, 400, 500, 700, 1000, 1500, 2000, 3000]  # (b) colour-bar ticks [kg]


def setup_style():
    import matplotlib as mpl
    mpl.rcParams.update({
        "font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm",
        "axes.formatter.use_mathtext": True, "font.size": 8, "axes.labelsize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.linewidth": 0.5, "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": INK, "ytick.color": INK, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.minor.width": 0.4, "ytick.minor.width": 0.4, "xtick.major.size": 2.5,
        "ytick.major.size": 2.5, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
        "xtick.direction": "out", "ytick.direction": "out", "axes.labelpad": 2.5,
        "xtick.major.pad": 2.0, "ytick.major.pad": 2.0, "axes.spines.top": False,
        "axes.spines.right": False, "pdf.fonttype": 42, "savefig.dpi": 300,
    })


def trimmed_cmap(name, lo, hi):
    """Single-hue ramp; values below the norm ('under') are the infeasible grey, NaN is left blank."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list(f"{name}_trim", plt.get_cmap(name)(np.linspace(lo, hi, 256)))
    cmap.set_under(C_INFEAS)
    cmap.set_bad("none")
    return cmap


def centres_to_edges(c):
    h = (c[1] - c[0]) / 2
    return np.r_[c - h, c[-1] + h]


def mark_optimum(ax, x, y):
    """The selected design: the same marker in every panel."""
    ax.plot(x, y, marker="*", ms=9, mfc=C_OPT, mec="white", mew=1.0, ls="none", zorder=10, clip_on=False)
    ax.plot(x, y, marker="*", ms=9, mfc="none", mec=INK, mew=0.4, ls="none", zorder=10.1, clip_on=False)


def make_figure(a, s, sc, mat):
    """Figure of one material (mat): aggregate a, summary s, shared scales sc."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm, Normalize
    from matplotlib.ticker import FixedLocator, MultipleLocator, NullLocator

    setup_style()
    W, H = 160, 130  # figure size [mm]
    fig = plt.figure(figsize=(W * MM, H * MM))

    def axes_mm(x0, y0, w, h):
        return fig.add_axes([x0 / W, y0 / H, w / W, h / H])

    def colorbar(ax, mappable, label, x0):
        pos = ax.get_position()
        cb = fig.colorbar(mappable, cax=fig.add_axes([x0 / W, pos.y0, 2.2 / W, pos.height]))
        cb.set_label(label, labelpad=3)
        cb.outline.set_linewidth(0.4)
        cb.ax.tick_params(width=0.4, length=2)
        return cb

    def title(ax, letter, text):
        ax.set_title(rf"$\bf{{({letter})}}$  {text}", loc="left", fontsize=8.5, pad=4)

    ax_a = axes_mm(13.0, 77.0, 48.0, 46.0)
    ax_b = axes_mm(92.0, 77.0, 48.0, 46.0)
    ax_c = axes_mm(13.0, 11.0, 127.0, 50.0)

    R, r = a["R"], a["r"]
    R_e, r_e = centres_to_edges(R), centres_to_edges(r)
    dR = R[1] - R[0]

    # ---------------- (a) tank design space: feasible share over (R, r) ----------------
    ax = ax_a
    share = np.where(a["n_pass"] > 0, a["n_pass"] / a["n_per_cell"] * 100, -1.0)  # -1: no passing design
    pm = ax.pcolormesh(R_e, r_e, share.T, cmap=trimmed_cmap("Blues", 0.3, 0.95),
                       norm=Normalize(0, sc["share_max"]), rasterized=True)
    R_fine = np.linspace(R_e[0], R_e[-1], 400)
    r_vol = np.sqrt(opt.V_required / (4 * np.pi**2 * R_fine))
    ax.plot(R_fine, r_vol, color=INK, lw=1.0, zorder=4)
    ax.set_xlim(R_e[0], R_e[-1]); ax.set_ylim(r_e[0], r_e[-1])
    x0 = R_e[0] + 0.7 * (R_e[-1] - R_e[0])  # label the volume boundary along the curve, on its infeasible side
    x1 = x0 + 0.1
    p0, p1 = ax.transData.transform([(x, np.interp(x, R_fine, r_vol)) for x in (x0, x1)])
    ax.annotate(r"$V = V_\mathrm{req}$", xy=(x0, np.interp(x0, R_fine, r_vol)), xytext=(1.5, -3.5),
                textcoords="offset points", rotation=np.degrees(np.arctan2(*(p1 - p0)[::-1])),
                rotation_mode="anchor", ha="left", va="top", fontsize=7)
    mark_optimum(ax, s["R"], s["r"])
    ax.set_xlabel(r"Major radius $R$ [m]")
    ax.set_ylabel(r"Minor radius $r$ [m]")
    ax.xaxis.set_major_locator(MultipleLocator(0.2)); ax.xaxis.set_minor_locator(MultipleLocator(0.1))
    ax.yaxis.set_major_locator(MultipleLocator(0.05))
    title(ax, "a", "Tank design space")
    cb = colorbar(ax, pm, r"Feasible share [%]", 62.0)
    cb.ax.yaxis.set_major_locator(MultipleLocator(10 if sc["share_max"] <= 80 else 20))

    # ---------------- (b) structural design space: lightest mass over (R, R_skin) ----------------
    ax = ax_b
    Rs_e = a["Rs_edges"]
    m_b = np.where(np.isfinite(a["Rs_min_m"]), a["Rs_min_m"], 0.5 * sc["m_lo"])  # below the norm: infeasible
    m_b = np.ma.masked_where(a["Rs_n_eval"] == 0, m_b)                       # outside the evaluated mesh
    pm = ax.pcolormesh(R_e, Rs_e, m_b.T, cmap=trimmed_cmap("Purples", 0.35, 1.0),
                       norm=LogNorm(sc["m_lo"], sc["m_hi"]), rasterized=True)
    mark_optimum(ax, s["R"], s["R_skin"])
    ax.set_xlim(R_e[0], R_e[-1]); ax.set_ylim(0.0, sc["Rs_top"])
    ax.set_xlabel(r"Major radius $R$ [m]")
    ax.set_ylabel(r"Cylinder radius $R_\mathrm{skin}$ [m]")
    ax.xaxis.set_major_locator(MultipleLocator(0.2)); ax.xaxis.set_minor_locator(MultipleLocator(0.1))
    ax.yaxis.set_major_locator(MultipleLocator(0.4)); ax.yaxis.set_minor_locator(MultipleLocator(0.1))
    title(ax, "b", "Structural design space")
    cb = colorbar(ax, pm, r"Minimum feasible mass [kg]", 141.0)
    cb.ax.yaxis.set_major_locator(FixedLocator([v for v in MASS_TICKS if sc["m_lo"] <= v <= sc["m_hi"]]))
    cb.ax.yaxis.set_minor_locator(NullLocator())
    cb.ax.yaxis.set_major_formatter(lambda v, _: f"{v:.0f}")

    # ---------------- (c) mass optimisation: lightest design at each R ----------------
    ax = ax_c
    path = a["path"]
    for R_lo, R_hi in s["R_runs"]:
        ax.axvspan(R_lo - dR / 2, R_hi + dR / 2, color=C_OPT, alpha=0.09, lw=0, zorder=0)
    R_lo, R_hi = max(s["R_runs"], key=lambda run: run[1] - run[0])  # label the widest shaded band only
    ax.text(0.5 * (R_lo + R_hi), 0.97, rf"within {100 * (NEAR - 1):.0f} % of minimum mass", fontsize=7,
            color=INK_2, ha="center", va="top", transform=ax.get_xaxis_transform())
    series = [(path[:, 3], INK, 1.3, "total"), (path[:, 4], C_TANK, 1.1, "tanks"),
              (path[:, 5], C_SHELL, 1.1, "shell")]
    last = np.flatnonzero(np.isfinite(path[:, 3]))[-1]
    for y, colour, lw, name in series:
        ax.plot(R, y, color=colour, lw=lw, zorder=3, solid_joinstyle="round")
        ax.text(R[last] + 0.012, y[last], name, fontsize=8, ha="left", va="center", clip_on=False)
    mark_optimum(ax, s["R"], s["m"])
    ax.set_xlim(R_e[0], R_e[-1]); ax.set_ylim(0, sc["mass_max"])
    ax.set_xlabel(r"Major radius $R$ [m]")
    ax.set_ylabel(r"Mass [kg]")
    ax.xaxis.set_major_locator(MultipleLocator(0.1)); ax.xaxis.set_minor_locator(MultipleLocator(0.05))
    ax.yaxis.set_major_locator(MultipleLocator(50)); ax.yaxis.set_minor_locator(MultipleLocator(25))
    title(ax, "c", "Mass optimisation")
    ax.set_title(mat.name, loc="right", fontsize=8.5, pad=4, color=INK_2)
    return fig


# ------------------------------------------------------------------------------------------------
# Text output
# ------------------------------------------------------------------------------------------------
def latex_int(n):
    return f"{n:,}".replace(",", r"\,")


def caption(s, mat):
    runs = ", ".join(rf"${lo:.2f}$--${hi:.2f}$\,m" for lo, hi in s["R_runs"])
    return (
        rf"\caption{{Design space of the toroidal propellant tanks and internal structural cylinder in {mat.name}. "
        rf"A full-factorial mesh of ${latex_int(s['n_total'])}$ configurations "
        r"($R$, $r$, $t$, $t_\mathrm{skin}$; wall thicknesses from the minimum manufacturable "
        rf"${1e3 * opt.t_min:g}$\,mm) was evaluated against all requirements, of which "
        rf"${latex_int(s['n_pass'])}$ (${100 * s['n_pass'] / s['n_total']:.1f}$\,\%) are feasible. "
        r"(a)~Share of wall-thickness combinations $(t, t_\mathrm{skin})$ that are feasible at each $(R, r)$; "
        r"the line is the minimum-volume boundary $V = V_\mathrm{req}$. "
        r"(b)~Lowest feasible tank and shell mass in each $(R, R_\mathrm{skin})$ bin "
        rf"($\Delta R_\mathrm{{skin}} = {R_SKIN_BIN:g}$\,m). "
        r"In (a) and (b), grey cells contain no feasible configuration and white lies outside the evaluated mesh. "
        r"(c)~Lightest feasible design at each $R$ and its tank and shell mass; shaded: within "
        rf"${100 * (NEAR - 1):.0f}$\,\% of the minimum mass ({runs}). "
        rf"The star marks the selected minimum-mass design: $R = {s['R']:.3f}$\,m, $r = {s['r']:.3f}$\,m, "
        rf"$t = {1e3 * s['t']:.2f}$\,mm, $R_\mathrm{{skin}} = {s['R_skin']:.3f}$\,m, "
        rf"$t_\mathrm{{skin}} = {1e3 * s['t_skin']:.2f}$\,mm, $L = {s['L']:.3f}$\,m, with a mass of "
        rf"${s['m']:.1f}$\,kg (tanks ${s['m_tank']:.1f}$\,kg, shell ${s['m_shell']:.1f}$\,kg).}}"
        "\n" rf"\label{{fig:shell-design-space-{slug(mat.name)}}}"
    )


if __name__ == "__main__":
    print("\n--- plot.py: aggregated design space per material, optima identical to shell.py ---")
    mats, aggs, sums = [], [], []
    for mat in opt.materials:
        res = opt.results_by_material[mat.name]
        if res.m_best is None:
            print(f"{mat.name}: no passing design, no figure")
            continue
        a = aggregate(mat)
        mats.append(mat); aggs.append(a); sums.append(summarise(a, res))

    scales = shared_scales(aggs, sums)
    for mat, a, s in zip(mats, aggs, sums):
        print(f"\n{mat.name}: evaluated {s['n_total']:,}, feasible {s['n_pass']:,}; minimum {s['m']:.2f} kg at "
              f"R = {s['R']:.3f} m, r = {s['r']:.3f} m, t = {1e3 * s['t']:.2f} mm, t_skin = {1e3 * s['t_skin']:.2f} mm")
        fig = make_figure(a, s, scales, mat)
        stem = HERE / f"design_space_overview_{slug(mat.name)}"
        for ext in ("pdf", "png"):
            fig.savefig(stem.with_suffix(f".{ext}"))
        print(f"saved {stem}.pdf and {stem}.png")
        print("\n" + caption(s, mat))
