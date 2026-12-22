"""
Figures summarising the sideband scan of scanSidebandRegions.py (its csv output), for choosing the SB1 boundary.
Method: docs/sidebandScan_Q.pdf.

Two csv formats are read:
  current scanSidebandRegions.py (first line "# sigma_f=... f_ref=... f_alt=..."): Q and its three parts
      (cost_stat, cost_nonuniformity, cost_SB2) are taken from the csv as computed by the scan; --f-ref, --f-alt,
      --sigma-f and --sb2 are ignored (they were set when the scan ran and are printed on the plots)
  earlier version (no "#" line): Q is recomputed from the per-region columns with the legacy approximation
      Q = sqrt( rho_SB1^2 + (L_SB1 * mism_SB1 * f_ref)^2 + (|L_SB2| * f_alt / sigma_f)^2 ), f_ref in units of sigma(f)

Figures (png + pdf in --outdir):
  Q_map_mlo_c         Q vs m_lo and c, for SB1 = not SR, m_tt > m_lo, |cos| < c (c_strip = c_hi); contour at
                      (1 + --plateau) * Q_min; markers for the minimum, the limited sideband, the full CR (and --chosen)
  Q_vs_c              Q and its parts vs c at the m_lo of the slice point
  Q_vs_mlo            Q and its parts vs m_lo at the c of the slice point
  Q_map_chi_cstrip    Q vs c_hi and c_strip at the slice point's m_lo (does the m_tt > 800 strip extend as far as the band?)
  slice point: --chosen if given, else --slice if given, else the minimum of Q_map_mlo_c.
  --chosen is optional: without it nothing "chosen" is drawn.
  Q_schemes           best Q of each sideband scheme (with --sep-csv also the separate-strip scheme)

Usage:
    python3 plotSidebandScan.py scanSidebandRegions.csv --sep-csv scanSidebandRegions_sepStrip.csv
    python3 plotSidebandScan.py scanSidebandRegions.csv --sep-csv scanSidebandRegions_sepStrip.csv --chosen 500 0.8
    python3 plotSidebandScan.py old_scan_fRef0p5.csv --f-ref 0.5 --outdir plots_fRef0p5     # earlier csv format
"""
import argparse
import csv
import math
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

try:
    import mplhep as hep
except ImportError:
    hep = None

INK, INK2 = "#191919", "#666666"
C_STAT, C_BIAS, C_SB2 = "#257de0", "#f47230", "#00b894"      # categorical slots 1-3
BLUES = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
CMAP = LinearSegmentedColormap.from_list("blues", BLUES)


# =================================================================================================================== #
#                                                      Inputs                                                         #
# =================================================================================================================== #
def load(path, args):
    lines = open(path).read().splitlines()
    settings_line = lines[0] if lines and lines[0].startswith("#") else None
    rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(l for l in lines if not l.startswith("#"))]
    if not rows:
        raise SystemExit("empty csv %s" % path)
    if settings_line:
        # current format: the scan already computed Q and its parts
        args.scan_settings = dict(item.split("=") for item in settings_line[1:].split())
        for r in rows:
            r["stat"], r["bias"], r["sb2"] = r["cost_stat"], r["cost_nonuniformity"], r["cost_SB2"]
        return rows
    # earlier format: recompute with the legacy approximation
    floated = [k for k in ("SB1", "SB1_PN") if "%s_rho" % k in rows[0]]
    for r in rows:
        r["stat"] = math.sqrt(sum(r["%s_rho" % k] ** 2 for k in floated))
        r["bias"] = math.sqrt(sum((r["%s_L" % k] * r["%s_mis" % k] * args.f_ref) ** 2 for k in floated))
        if args.sb2 == "fixed":
            r["sb2"] = abs(r["SB2_L"]) * args.f_alt / args.sigma_f
        else:
            r["sb2"] = math.hypot(r["SB2_rho"], r["SB2_L"] * r["SB2_mis"] * args.f_ref)
        r["Q"] = math.sqrt(r["stat"] ** 2 + r["bias"] ** 2 + r["sb2"] ** 2)
    return rows


def key(m_lo, c_hi, c_strip):
    return (round(m_lo, 3), round(c_hi, 3), round(c_strip, 3))


def find(rows, cfg):
    k = key(*cfg)
    for r in rows:
        if key(r["m_lo"], r["c_hi"], r["c_strip"]) == k:
            return r
    return None


# =================================================================================================================== #
#                                                      Styling                                                        #
# =================================================================================================================== #
def setup():
    if hep:
        plt.style.use(hep.style.CMS)
    plt.rcParams.update({"axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                         "text.color": INK, "legend.frameon": False})


def label(ax, args):
    if hep:
        hep.cms.label(ax=ax, label=args.label, data=False, rlabel=args.rlabel, loc=0, fontsize=18)
    else:
        ax.set_title("CMS %s" % args.label, loc="left", fontweight="bold")
        ax.set_title(args.rlabel, loc="right")


def save(fig, args, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(args.outdir, "%s.%s" % (name, ext)), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("  %s/%s.{png,pdf}" % (args.outdir, name))


def q_title(args):
    return "Q  [units of $\\sigma(f)$]"


def note(args):
    st = getattr(args, "scan_settings", None)
    if st:
        sb2 = "SB2 floated" if st.get("float_sb2") == "1" else "SB2 fixed at SM, $f_{alt} = %s$" % st["f_alt"]
        return "$\\sigma(f) = %s$, $f_{ref} = %s$;  %s" % (st["sigma_f"], st["f_ref"], sb2)
    sb2 = ("SB2 fixed at SM, cost at $f_{SB2} = %g$, $\\sigma(f) = %g$" % (args.f_alt, args.sigma_f) if args.sb2 == "fixed"
           else "SB2 floated")
    return "$f_{ref} = %g\\,\\sigma(f)$;  %s" % (args.f_ref, sb2)


# =================================================================================================================== #
#                                                      Figures                                                        #
# =================================================================================================================== #
def grid_values(rows, xs, ys, xget, yget, sel):
    z = np.full((len(ys), len(xs)), np.nan)
    ix = {round(x, 3): i for i, x in enumerate(xs)}
    iy = {round(y, 3): j for j, y in enumerate(ys)}
    for r in rows:
        if sel(r):
            z[iy[round(yget(r), 3)], ix[round(xget(r), 3)]] = r["Q"]
    return z


def edges(v):
    v = np.asarray(v, float)
    d = np.diff(v)
    return np.concatenate([[v[0] - d[0] / 2], v[:-1] + d / 2, [v[-1] + d[-1] / 2]])


def draw_map(ax, fig, xs, ys, z, qmin, args, xlabel, ylabel):
    vmax = (1 + args.zmax) * qmin
    mesh = ax.pcolormesh(edges(xs), edges(ys), z, cmap=CMAP, vmin=qmin, vmax=vmax, shading="flat")
    cb = fig.colorbar(mesh, ax=ax, extend="max", pad=0.02)
    cb.set_label(q_title(args))
    X, Y = np.meshgrid(xs, ys)
    zc = np.where(np.isnan(z), 10 * vmax, z)
    cs = ax.contour(X, Y, zc, levels=[(1 + args.plateau) * qmin], colors=INK, linewidths=2, linestyles="--")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    return cs


def marker(ax, x, y, style, text, dx=0, dy=0):
    ax.plot([x], [y], style, ms=22 if style == "*" else 13, color=INK if style == "*" else C_BIAS, mec="white", mew=2, zorder=5)
    if text:
        ax.annotate(text, (x, y), xytext=(8 + dx, 6 + dy), textcoords="offset points", fontsize=14, color=INK,
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))


def fig_map_mlo_c(rows, args):
    shape = [r for r in rows if abs(r["c_strip"] - r["c_hi"]) < 1e-6]
    xs = sorted({r["m_lo"] for r in shape})
    ys = sorted({round(r["c_hi"], 3) for r in shape})
    z = grid_values(shape, xs, ys, lambda r: r["m_lo"], lambda r: r["c_hi"], lambda r: True)
    best = min(shape, key=lambda r: r["Q"])
    fig, ax = plt.subplots(figsize=(11, 8.5))
    draw_map(ax, fig, xs, ys, z, best["Q"], args, "SB1 lower edge $m_{lo}$ [GeV]", "SB1 edge $|\\cos\\theta^{*}| < c$")
    marker(ax, best["m_lo"], best["c_hi"], "*", "minimum %.3f" % best["Q"], dy=6)
    ch = find(shape, (args.chosen[0], args.chosen[1], args.chosen[1])) if args.chosen else None
    if ch:
        marker(ax, ch["m_lo"], ch["c_hi"], "o", "chosen %.3f" % ch["Q"], dy=-24)
    for cfg, text, st in (((600, 0.6, 0.6), "limited sideband", "s"), ((xs[0], 1.0, 1.0), "full CR", "^")):
        r = find(shape, cfg)
        if r:
            marker(ax, r["m_lo"], r["c_hi"], st, "%s %.3f" % (text, r["Q"]), dy=-24 if cfg[1] == 1.0 else 0)
    leg = ax.legend([plt.Line2D([], [], ls="--", color="white", lw=2)], ["Q < %.2f $\\times$ Q$_{min}$" % (1 + args.plateau)],
                    loc="lower left", fontsize=14)
    for t in leg.get_texts():
        t.set_color("white")
    ax.text(0.02, 0.17, "SB1 = not SR, $m_{t\\bar{t}} > m_{lo}$, $|\\cos\\theta^{*}| < c$", transform=ax.transAxes,
            fontsize=13, color="white")
    ax.text(0.02, 0.11, note(args), transform=ax.transAxes, fontsize=12, color="white")
    label(ax, args)
    save(fig, args, "Q_map_mlo_c")


def parts_plot(ax, xs, rs, xlabel, chosen_x, best_x, args):
    q = [r["Q"] for r in rs]
    ax.plot(xs, q, "-o", color=INK, lw=2.5, ms=8, label="Q (total)")
    ax.plot(xs, [r["stat"] for r in rs], "-o", color=C_STAT, lw=2, ms=8, label="statistical")
    ax.plot(xs, [r["bias"] for r in rs], "-s", color=C_BIAS, lw=2, ms=8, label="SB1 non-uniformity")
    ax.plot(xs, [r["sb2"] for r in rs], "-^", color=C_SB2, lw=2, ms=8,
            label="SB2 floated" if (getattr(args, "scan_settings", {}).get("float_sb2") == "1" or
                                    (not getattr(args, "scan_settings", None) and args.sb2 == "floating")) else "SB2 fixed at SM")
    if chosen_x is not None:
        ax.axvline(chosen_x, color=INK2, lw=1.5, ls="--")
        ax.text(chosen_x, 0.30, "chosen ", transform=ax.get_xaxis_transform(), ha="right", rotation=90, fontsize=13, color=INK2)
    if chosen_x is None or abs(best_x - chosen_x) > 1e-6:
        ax.axvline(best_x, color=INK2, lw=1.5, ls=":")
        ax.text(best_x, 0.30, "minimum ", transform=ax.get_xaxis_transform(), ha="right", rotation=90, fontsize=13, color=INK2)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(q_title(args))
    ax.set_ylim(0, min(max(q) * 1.15, (1 + 3 * args.zmax) * min(q)))
    ax.legend(loc="best", fontsize=14)
    ax.grid(axis="y", color="#e5e5e5", lw=1)
    ax.set_axisbelow(True)


def fig_vs_c(rows, args):
    m0 = args.slice[0]
    rs = sorted([r for r in rows if abs(r["c_strip"] - r["c_hi"]) < 1e-6 and abs(r["m_lo"] - m0) < 1e-6], key=lambda r: r["c_hi"])
    if not rs:
        print("  no rows at m_lo = %g, skipping Q_vs_c" % m0)
        return
    best = min(rs, key=lambda r: r["Q"])
    fig, ax = plt.subplots(figsize=(11, 8.5))
    parts_plot(ax, [r["c_hi"] for r in rs], rs, "SB1 edge $|\\cos\\theta^{*}| < c$   ($m_{lo}$ = %g GeV)" % m0, args.chosen[1] if args.chosen else None, best["c_hi"], args)
    label(ax, args)
    save(fig, args, "Q_vs_c")


def fig_vs_mlo(rows, args):
    c0 = args.slice[1]
    rs = sorted([r for r in rows if abs(r["c_strip"] - c0) < 1e-6 and abs(r["c_hi"] - c0) < 1e-6], key=lambda r: r["m_lo"])
    if not rs:
        print("  no rows at c = %g, skipping Q_vs_mlo" % c0)
        return
    best = min(rs, key=lambda r: r["Q"])
    fig, ax = plt.subplots(figsize=(11, 8.5))
    parts_plot(ax, [r["m_lo"] for r in rs], rs, "SB1 lower edge $m_{lo}$ [GeV]   ($|\\cos\\theta^{*}| < %g$)" % c0, args.chosen[0] if args.chosen else None, best["m_lo"], args)
    label(ax, args)
    save(fig, args, "Q_vs_mlo")


def fig_map_chi_cstrip(rows, args):
    m0 = args.slice[0]
    sel = [r for r in rows if abs(r["m_lo"] - m0) < 1e-6]
    if not sel:
        return
    xs = sorted({round(r["c_hi"], 3) for r in sel})
    ys = sorted({round(r["c_strip"], 3) for r in sel})
    z = grid_values(sel, xs, ys, lambda r: r["c_hi"], lambda r: r["c_strip"], lambda r: True)
    best = min(sel, key=lambda r: r["Q"])
    fig, ax = plt.subplots(figsize=(11, 8.5))
    draw_map(ax, fig, xs, ys, z, best["Q"], args, "band edge $|\\cos\\theta^{*}| < c_{hi}$  ($m_{lo} < m_{t\\bar{t}} <$ 800 GeV)",
             "strip edge $|\\cos\\theta^{*}| < c_{strip}$  ($m_{t\\bar{t}} >$ 800 GeV)")
    ax.plot([xs[0], xs[-1]], [xs[0], xs[-1]], color=INK2, lw=1, ls=":")
    marker(ax, best["c_hi"], best["c_strip"], "*", "minimum %.3f" % best["Q"])
    ch = find(sel, (m0, args.chosen[1], args.chosen[1])) if args.chosen else None
    if ch:
        marker(ax, ch["c_hi"], ch["c_strip"], "o", "chosen %.3f" % ch["Q"], dy=-24)
    ax.text(0.02, 0.96, "$m_{lo}$ = %g GeV; $c_{strip} = 0.4$: strip in SB2" % m0, transform=ax.transAxes, fontsize=13, color=INK2, va="top")
    ax.text(0.02, 0.90, note(args), transform=ax.transAxes, fontsize=12, color=INK2, va="top")
    label(ax, args)
    save(fig, args, "Q_map_chi_cstrip")


def fig_schemes(rows, sep, args):
    shape = [r for r in rows if abs(r["c_strip"] - r["c_hi"]) < 1e-6]
    entries = []
    b = min(rows, key=lambda r: r["Q"])
    entries.append(("best (SB1 incl. strip)\n%g / %g / %g" % (b["m_lo"], b["c_hi"], b["c_strip"]), b["Q"], C_STAT))
    ch = find(rows, (args.chosen[0], args.chosen[1], args.chosen[1])) if args.chosen else None
    if ch:
        entries.append(("chosen\n%g / %g" % (args.chosen[0], args.chosen[1]), ch["Q"], C_STAT))
    xs0 = min(r["m_lo"] for r in rows)
    for cfg, text in (((xs0, 1.0, 1.0), "full control region"), ((600, 0.6, 0.6), "limited sideband\n600 / 0.6")):
        r = find(shape, cfg)
        if r:
            entries.append((text, r["Q"], C_STAT))
    no_strip = [r for r in rows if abs(r["c_strip"] - 0.4) < 1e-6]
    if no_strip:
        r = min(no_strip, key=lambda r: r["Q"])
        entries.append(("best with strip in SB2\n%g / %g" % (r["m_lo"], r["c_hi"]), r["Q"], C_BIAS))
    if sep:
        r = min(sep, key=lambda r: r["Q"])
        entries.append(("best with separate strip\n%g / %g / %g" % (r["m_lo"], r["c_hi"], r["c_strip"]), r["Q"], C_BIAS))
        r = find(sep, (500., 0.8, 0.8))
        if r:
            entries.append(("separate strip, proposal\n500 / 0.8 / 0.8", r["Q"], C_BIAS))
    fig, ax = plt.subplots(figsize=(11, 1.1 * len(entries) + 2.5))
    y = np.arange(len(entries))[::-1]
    ax.barh(y, [e[1] for e in entries], height=0.62, color=[e[2] for e in entries], edgecolor="white", linewidth=2)
    for yi, e in zip(y, entries):
        ax.text(e[1] + 0.005, yi, "%.3f" % e[1], va="center", fontsize=14, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels([e[0] for e in entries], fontsize=13)
    ax.set_xlabel(q_title(args))
    ax.set_xlim(0, max(e[1] for e in entries) * 1.18)
    ax.tick_params(axis="y", which="both", length=0)
    ax.text(0.98, 0.02, "m$_{lo}$ / c$_{hi}$ / c$_{strip}$\n" + note(args), transform=ax.transAxes, ha="right", va="bottom",
            fontsize=12, color=INK2)
    label(ax, args)
    save(fig, args, "Q_schemes")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("csv", help="csv of scanSidebandRegions.py (SB1 incl. strip)")
    p.add_argument("--sep-csv", default=None, help="csv of scanSidebandRegions.py --separate-strip (optional)")
    p.add_argument("--chosen", type=float, nargs=2, default=None, metavar=("M_LO", "C"), help="mark a chosen SB1 (optional)")
    p.add_argument("--slice", type=float, nargs=2, default=None, metavar=("M_LO", "C"),
                   help="where the 1D slices go through (default: --chosen, else the minimum)")
    p.add_argument("--f-ref", type=float, default=1.0, help="the --f-ref the csv was made with")
    p.add_argument("--sb2", choices=["fixed", "floating"], default="fixed")
    p.add_argument("--f-alt", type=float, default=1.0, help="SB2 fixed: true f in SB2 for its cost (1 = no spin correlation)")
    p.add_argument("--sigma-f", type=float, default=0.189, help="SB2 fixed: sigma(f) of the fit (Combine)")
    p.add_argument("--plateau", type=float, default=0.05, help="contour at (1 + plateau) * Q_min")
    p.add_argument("--zmax", type=float, default=0.5, help="colour scale up to (1 + zmax) * Q_min")
    p.add_argument("--label", default="Internal", help="text after CMS Simulation")
    p.add_argument("--rlabel", default="gen level, UL18")
    p.add_argument("--outdir", default="plots_sidebandScan")
    args = p.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    setup()
    rows = load(args.csv, args)
    sep = load(args.sep_csv, args) if args.sep_csv else None
    best = min(rows, key=lambda r: r["Q"])
    print("%s: %d configurations, minimum Q = %.4f at m_lo %g, c_hi %g, c_strip %g" % (args.csv, len(rows), best["Q"], best["m_lo"], best["c_hi"], best["c_strip"]))
    if args.slice is None:
        shape_best = min((r for r in rows if abs(r["c_strip"] - r["c_hi"]) < 1e-6), key=lambda r: r["Q"])
        args.slice = list(args.chosen) if args.chosen else [shape_best["m_lo"], shape_best["c_hi"]]
    print("1D slices through m_lo %g, c %g" % tuple(args.slice))
    ch = find(rows, (args.chosen[0], args.chosen[1], args.chosen[1])) if args.chosen else None
    if ch:
        print("chosen %g / %g: Q = %.4f (%+.1f%% vs the minimum)" % (args.chosen[0], args.chosen[1], ch["Q"], 100 * (ch["Q"] / best["Q"] - 1)))
    fig_map_mlo_c(rows, args)
    fig_vs_c(rows, args)
    fig_vs_mlo(rows, args)
    fig_map_chi_cstrip(rows, args)
    fig_schemes(rows, sep, args)


if __name__ == "__main__":
    main()
