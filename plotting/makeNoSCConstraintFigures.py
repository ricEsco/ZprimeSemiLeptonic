"""
Two slide figures explaining why NoSC_f_SB is constrained and why it has the largest impact on NoSC_f (option (b)).

  NoSC_response_matrix   D~ shift per unit parameter, D~(+1) - D~(0), in each reco region:
                           rows = reco SR / reco SB, columns = NoSC_f / NoSC_f_SB
                           diagonal: each region measures "its" parameter;
                           off-diagonal: the migration arrows (gen SB -> reco SR, gen SR -> reco SB) couple them
  NoSC_correlation       the 2 dNLL = 1 contour of (NoSC_f, NoSC_f_SB) for a Gaussian with the fitted widths and the
                           correlation implied by the impact (rho = impact / sigma(f)): its horizontal extent is the
                           profiled interval of NoSC_f, its slice at NoSC_f_SB = 0 the interval with NoSC_f_SB fixed;
                           and the quadrature split of sigma(f)

All numbers are inputs (defaults: UL18, e/mu+jets combined, Asimov at f = 0, sideband 600 GeV / 0.6):
  D~ values from plotNoSCTemplates.py (Dtilde_<year>_combined.csv), sigma(f) from the likelihood scan (step 5),
  sigma(f_SB) as post-fit width and the impact from the impacts (step 6).

Usage:
    python3 makeNoSCConstraintFigures.py
    python3 makeNoSCConstraintFigures.py --sr 0.447 0.098 0.417 --sb 0.272 0.237 0.062 --sigma-f 0.19 --sigma-fsb 0.349 --impact 0.044
Needs matplotlib (and mplhep for the CMS style; plain matplotlib otherwise).
"""
import argparse
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Ellipse

try:
    import mplhep as hep
except ImportError:
    hep = None

INK, INK2, GRID = "#191919", "#666666", "#dddddd"
BLUE, ORANGE = "#257de0", "#f47230"            # validated categorical slots 1 and 2
SEQ = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#0f4a96"]   # one-hue sequential ramp (magnitude)


def cms(ax, text, year_lumi):
    if hep is not None:
        hep.cms.label(ax=ax, label=text, data=False, rlabel=year_lumi, loc=0, fontsize=15)
    else:
        ax.set_title("CMS %s" % text, loc="left", fontsize=16, fontweight="bold")


def response_matrix(args, out):
    d_sr, d_sb = args.sr, args.sb
    # D~(+1) - D~(0) per unit parameter
    m = np.array([[d_sr[1] - d_sr[0], d_sr[2] - d_sr[0]],
                  [d_sb[1] - d_sb[0], d_sb[2] - d_sb[0]]])
    mag = np.abs(m)
    if hep is not None:
        plt.style.use(hep.style.CMS)
    fig, ax = plt.subplots(figsize=(9.5, 7.5))
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("seq", SEQ)
    ax.imshow(mag, cmap=cmap, vmin=0., vmax=1.15 * mag.max(), aspect="auto")
    notes = [["gen-SR events\n(the measurement)", "gen-SB events that\nmigrated into the reco SR"],
             ["gen-SR events that\nlanded in the reco SB", "gen-SB events\n(the constraint)"]]
    for i in range(2):
        for j in range(2):
            dark = mag[i, j] > 0.55 * mag.max()
            col = "white" if dark else INK
            ax.text(j, i - 0.12, "%+.3f" % m[i, j], ha="center", va="center", fontsize=30, fontweight="bold", color=col)
            rel = mag[i, j] / mag[i, i]
            ax.text(j, i + 0.08, "(%.0f%% of the diagonal)" % (100 * rel) if i != j else "", ha="center", va="center",
                    fontsize=14, color=col)
            ax.text(j, i + 0.28, notes[i][j], ha="center", va="center", fontsize=13, color=col, linespacing=1.15)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["NoSC_f = +1\n(gen SR reweighted)", "NoSC_f_SB = +1\n(gen sideband reweighted)"], fontsize=15)
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["reco SR\n" + r"$\tilde{D}_0$ = %.3f" % d_sr[0], "reco SB\n" + r"$\tilde{D}_0$ = %.3f" % d_sb[0]], fontsize=15)
    ax.tick_params(length=0, which="both")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks([0.5], minor=True)
    ax.set_yticks([0.5], minor=True)
    ax.grid(which="minor", color="white", linewidth=6, linestyle="-")
    ax.grid(which="major", visible=False)
    ax.set_title(r"Shift of the reco-level $\tilde{D}$ per unit parameter:  $\tilde{D}(+1) - \tilde{D}(0)$",
                 fontsize=17, pad=48, color=INK)
    cms(ax, "Private Work", args.lumi)
    fig.text(0.5, 0.015, "%s, option (b), signal templates of the Combine input; " % args.label +
             r"$\tilde{D} = 5\,A$ from the 2-bin asymmetry", ha="center", fontsize=12, color=INK2)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, "NoSC_response_matrix.%s" % ext), dpi=300)
    plt.close(fig)
    return m


def correlation(args, out):
    sf, sb, imp = args.sigma_f, args.sigma_fsb, args.impact
    rho = -abs(imp) / sf if args.impact_sign < 0 else abs(imp) / sf
    cond = sf * math.sqrt(1 - rho ** 2)            # sigma(f) with NoSC_f_SB fixed
    cov = np.array([[sf ** 2, rho * sf * sb], [rho * sf * sb, sb ** 2]])
    vals, vecs = np.linalg.eigh(cov)
    k = 1.0                                         # 2 dNLL = 1: projections are the 1D 68% intervals
    angle = math.degrees(math.atan2(vecs[1, 1], vecs[0, 1]))

    if hep is not None:
        plt.style.use(hep.style.CMS)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(15, 7.2), gridspec_kw={"width_ratios": [1.25, 1]})

    # ---- left: the contour
    ax.add_patch(Ellipse((0, 0), 2 * k * math.sqrt(vals[1]), 2 * k * math.sqrt(vals[0]), angle=angle,
                         facecolor=BLUE, alpha=0.15, edgecolor=BLUE, linewidth=2.5, label=r"2$\Delta$NLL = 1 contour"))
    # profiled 1D interval of f = horizontal extent of the contour (tangent points at f = +-sigma_f);
    # interval with f_SB fixed at 0 = slice of the contour along f_SB = 0
    y_bar = -1.3 * sb
    for x in (-sf, sf):
        ax.plot([x, x], [y_bar, x * rho * sb / sf], color=BLUE, linestyle=":", linewidth=1.5)
    ax.errorbar([0], [y_bar], xerr=[[sf], [sf]], fmt="none", ecolor=BLUE, elinewidth=3, capsize=7,
                label=r"$\sigma$(NoSC_f), NoSC_f_SB profiled: $\pm$%.3f" % sf)
    ax.errorbar([0], [0], xerr=[[cond], [cond]], fmt="none", ecolor=ORANGE, elinewidth=3, capsize=7,
                label=r"$\sigma$(NoSC_f), NoSC_f_SB fixed at 0: $\pm$%.3f" % cond)
    xs = np.linspace(-2.1 * sf, 2.1 * sf, 2)
    ax.plot(xs, rho * sb / sf * xs, color=INK2, linestyle="--", linewidth=1.5,
            label=r"best NoSC_f_SB for each NoSC_f (slope $\rho\,\sigma_{SB}/\sigma_f$)")
    ax.axhline(0, color=GRID, linewidth=1, zorder=0)
    ax.axvline(0, color=GRID, linewidth=1, zorder=0)
    ax.set_xlim(-2.2 * sf, 2.2 * sf)
    ax.set_ylim(-1.6 * sb, 2.3 * sb)
    ax.set_xlabel("NoSC_f (POI)")
    ax.set_ylabel("NoSC_f_SB")
    ax.legend(loc="upper left", fontsize=13, frameon=False)
    ax.text(0.97, 0.05, r"$\rho$ = %+.2f" % rho + "\n" + r"$\sigma_{SB}$ = %.3f" % sb, transform=ax.transAxes,
            ha="right", va="bottom", fontsize=15, color=INK)
    cms(ax, "Private Work", args.lumi)

    # ---- right: quadrature split of sigma(f)
    parts = [("total, NoSC_f_SB profiled", sf, BLUE), ("NoSC_f_SB fixed at 0", cond, ORANGE),
             ("from NoSC_f_SB (impact)", abs(imp), INK2)]
    y = np.arange(len(parts))[::-1]
    bx.barh(y, [p[1] for p in parts], color=[p[2] for p in parts], height=0.5)
    for yi, (lab, v, _) in zip(y, parts):
        bx.text(v + 0.004, yi, "%.3f" % v, va="center", fontsize=16, color=INK)
    bx.set_yticks(y)
    bx.set_yticklabels([p[0] for p in parts], fontsize=15)
    bx.set_xlim(0, 1.3 * sf)
    bx.set_xlabel(r"uncertainty on NoSC_f")
    bx.tick_params(axis="y", length=0)
    bx.grid(axis="x", color=GRID)
    share = (imp / sf) ** 2
    bx.set_title(r"$%.3f^2 = %.3f^2 + %.3f^2$" % (sf, cond, abs(imp)) + "\n" +
                 "NoSC_f_SB: %.1f%% of the variance, +%.1f%% on the width" % (100 * share, 100 * (sf / cond - 1)),
                 fontsize=15, color=INK, pad=12)
    fig.text(0.5, 0.01, "%s, Asimov at NoSC_f = 0. Gaussian approximation: widths from the fit, " % args.label +
             r"$\rho$ = impact / $\sigma_f$ (%.3f / %.3f)" % (imp, sf), ha="center", fontsize=12, color=INK2)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, "NoSC_correlation.%s" % ext), dpi=300)
    plt.close(fig)
    return rho, cond


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--sr", type=float, nargs=3, default=[0.447, 0.098, 0.417], metavar=("NOM", "F_UP", "FSB_UP"),
                   help="reco-SR D~: nominal, NoSC_f = +1, NoSC_f_SB = +1")
    p.add_argument("--sb", type=float, nargs=3, default=[0.272, 0.237, 0.062], metavar=("NOM", "F_UP", "FSB_UP"),
                   help="reco-SB D~: nominal, NoSC_f = +1, NoSC_f_SB = +1")
    p.add_argument("--sigma-f", type=float, default=0.19, help="68%% CL half width of NoSC_f (likelihood scan)")
    p.add_argument("--sigma-fsb", type=float, default=0.349, help="post-fit width of NoSC_f_SB (impacts)")
    p.add_argument("--impact", type=float, default=0.044, help="impact of NoSC_f_SB on NoSC_f (impacts)")
    p.add_argument("--impact-sign", type=int, default=-1, choices=[-1, 1],
                   help="sign of the shift of NoSC_f for NoSC_f_SB at +1 sigma (impacts: impact+), = sign of rho")
    p.add_argument("--label", default="UL18, e/#mu+jets combined".replace("#mu", r"$\mu$"))
    p.add_argument("--lumi", default=r"59.8 fb$^{-1}$ (13 TeV)")
    p.add_argument("--outdir", default="plots/UL18/NoSCConstraint")
    args = p.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    m = response_matrix(args, args.outdir)
    rho, cond = correlation(args, args.outdir)
    print("D~ shift per unit parameter (rows reco SR, SB; columns NoSC_f, NoSC_f_SB):\n%s" % np.array2string(m, precision=3))
    print("rho(NoSC_f, NoSC_f_SB) = %+.3f, sigma(f) = %.3f profiled, %.3f with NoSC_f_SB fixed" % (rho, args.sigma_f, cond))
    print("written: %s/NoSC_response_matrix.{png,pdf}, %s/NoSC_correlation.{png,pdf}" % (args.outdir, args.outdir))


if __name__ == "__main__":
    main()
