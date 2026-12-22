"""
Where the reco-SR events come from in the gen-level strength map, and what alpha / D~ and NoSC weights they carry.
Reads the per-event branches of the TTToSemiLeptonic AnalysisTree written by the Analysis module (no rerun needed):
    gen_M_tt, gen_cosThetaStar         gen position of the event (EntanglementGenOutput)
    alpha_<obs>                        inclusive-map alpha at that position (EntanglementNoSCReweighting)
    weight_NoSC_<obs>_up / _down       NoSC weights, f = +1 / -1 (EntanglementNoSCReweighting)
    gen_<obs>                          gen observable (for the measured map)
    reco_region                        0 Outside, 1 Sideband, 2 SR (EntanglementRecoRegion)
    is_toptag_reconstruction           best chi2 candidate top-tagged = Merged (SpinCorrelations)
    eventweight                        event weight (SpinCorrelations)
Selection per topology: reco_region == 2, gen_semilep == 1, and Merged: is_toptag_reconstruction, Resolved: not.

Figures (png + pdf in --outdir), for each topology T in --topologies and for their sum ("Combined"):
  Dtilde_map_recoSR_<T>        <D~> per gen (m_tt, cos theta*) cell over the reco-SR events = the inclusive map, shown
                               only where reco-SR events land; gen SR box and the D~ = 1/3 contour drawn
  Events_map_recoSR_<T>        weighted reco-SR events per gen cell (where they come from)
  Dtilde_map_measured_<T>      D~ measured on the reco-SR events themselves: prefactor * <sign(gen_<obs>)> * D~ factor
                               per cell (--measured-rebin to beat the statistics); if it differs from the inclusive map
                               the selection sculpts the asymmetry and the inclusive map is not the right alpha here
Comparison of the topologies (normalised to unit area):
  Dtilde_dist_recoSR           per-event D~ = factor * alpha_<obs> of the reco-SR events; mean and fraction above 1/3
  NoSCweight_dist_recoSR       per-event NoSC weight (up = no spin correlation; --nosc-down adds f = -1)

Usage:
    python3 plotRecoSRStrength.py --analysis-dir "/data/dust/.../{lep}/workdir_Analysis_UL18_{lep}/"
    python3 plotRecoSRStrength.py ... --topologies Merged              # merged only (today's SR)
    python3 plotRecoSRStrength.py ... --topologies Merged Resolved --measured-rebin 4 2
"""
import argparse
import glob
import os

import numpy as np
import ROOT
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

try:
    import mplhep as hep
except ImportError:
    hep = None

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)

INK, INK2 = "#191919", "#666666"
TOPO_COLORS = {"Merged": "#257de0", "Resolved": "#f47230", "Combined": "#191919"}   # categorical slots 1, 2 + ink
BLUES = ["#eef5fe", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
CMAP_EVENTS = LinearSegmentedColormap.from_list("blues", BLUES)
# diverging around the entanglement threshold: orange below, neutral grey at 1/3, blue above
CMAP_DTILDE = LinearSegmentedColormap.from_list("dtilde", ["#a8410f", "#f47230", "#fbd2b8", "#e6e6e6", "#9dc8f7", "#257de0", "#0e3d7e"])
THRESHOLD = 1. / 3.
SR_M, SR_C = 800., 0.4
TOPO_CUT = {"Merged": "is_toptag_reconstruction", "Resolved": "!is_toptag_reconstruction"}


# =================================================================================================================== #
#                                                      Inputs                                                         #
# =================================================================================================================== #
def input_files(args):
    files = []
    for lep in args.channels:
        d = args.analysis_dir.format(lep=lep)
        found = sorted(glob.glob(os.path.join(d, args.pattern.format(year=args.year))))
        if not found:
            raise SystemExit("no files matching %s in %s" % (args.pattern.format(year=args.year), d))
        files += found
    return files


def check_branches(files, args):
    f = ROOT.TFile.Open(files[0])
    t = f.Get(args.tree)
    if not t:
        raise SystemExit("no tree %s in %s" % (args.tree, files[0]))
    need = ["gen_M_tt", "gen_cosThetaStar", "gen_semilep", "reco_region", "is_toptag_reconstruction", args.weight,
            "alpha_" + args.obs, "weight_NoSC_%s_up" % args.obs, "weight_NoSC_%s_down" % args.obs, "gen_" + args.obs]
    missing = [b for b in need if not t.GetBranch(b)]
    f.Close()
    if missing:
        raise SystemExit("branches missing in %s: %s" % (files[0], ", ".join(missing)))


def book(df, args, ax_m, ax_c):
    """lazy RDataFrame results for one selection"""
    nm, m_lo, m_hi = ax_m
    nc, c_lo, c_hi = ax_c
    df = (df.Define("w_", "(double)%s" % args.weight)
            .Define("dt_", "%.6f * alpha_%s" % (args.dtilde_factor, args.obs))
            .Define("dt_meas_", "%.6f * %.6f * (gen_%s >= 0 ? 1. : -1.)" % (args.dtilde_factor, args.prefactor, args.obs))
            .Define("m_", "std::min(std::max((double)gen_M_tt, %.6f), %.6f)" % (m_lo + 1e-3, m_hi - 1e-3))   # overflow -> last bin
            .Define("c_", "(double)gen_cosThetaStar")
            .Define("wup_", "(double)weight_NoSC_%s_up" % args.obs)
            .Define("wdn_", "(double)weight_NoSC_%s_down" % args.obs))
    nb = args.weight_bins
    return {
        "n":     df.Histo2D(("n", "", nm, m_lo, m_hi, nc, c_lo, c_hi), "m_", "c_", "w_"),
        "dt":    df.Profile2D(("dt", "", nm, m_lo, m_hi, nc, c_lo, c_hi), "m_", "c_", "dt_", "w_"),
        "meas":  df.Profile2D(("meas", "", nm, m_lo, m_hi, nc, c_lo, c_hi), "m_", "c_", "dt_meas_", "w_"),
        "dt1":   df.Histo1D(("dt1", "", args.dtilde_bins, args.dtilde_range[0], args.dtilde_range[1]), "dt_", "w_"),
        "wup":   df.Histo1D(("wup", "", nb, args.weight_range[0], args.weight_range[1]), "wup_", "w_"),
        "wdn":   df.Histo1D(("wdn", "", nb, args.weight_range[0], args.weight_range[1]), "wdn_", "w_"),
        "sum_w": df.Sum("w_"),
        "sum_wdt": df.Define("wdt_", "w_ * dt_").Sum("wdt_"),
        "sum_wthr": df.Define("wthr_", "dt_ > %.10f ? w_ : 0." % THRESHOLD).Sum("wthr_"),
        "count": df.Count(),
    }


def to_np2(h, profile=False):
    nx, ny = h.GetNbinsX(), h.GetNbinsY()
    z = np.full((ny, nx), np.nan)
    for i in range(1, nx + 1):
        for j in range(1, ny + 1):
            if profile:
                b = h.GetBin(i, j)
                if h.GetBinEntries(b) > 0:
                    z[j - 1, i - 1] = h.GetBinContent(i, j)
            else:
                v = h.GetBinContent(i, j)
                z[j - 1, i - 1] = v if v > 0 else np.nan
    xe = np.array([h.GetXaxis().GetBinLowEdge(i) for i in range(1, nx + 2)])
    ye = np.array([h.GetYaxis().GetBinLowEdge(j) for j in range(1, ny + 2)])
    return xe, ye, z


def to_np1(h):
    n = h.GetNbinsX()
    y = np.array([h.GetBinContent(i) for i in range(1, n + 1)])
    y[0] += h.GetBinContent(0)            # under/overflow into the edge bins
    y[-1] += h.GetBinContent(n + 1)
    e = np.array([h.GetXaxis().GetBinLowEdge(i) for i in range(1, n + 2)])
    return e, y


# =================================================================================================================== #
#                                                      Styling                                                        #
# =================================================================================================================== #
def setup():
    if hep:
        plt.style.use(hep.style.CMS)
    plt.rcParams.update({"axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                         "text.color": INK, "legend.frameon": False})


def label(ax, args, extra=""):
    if hep:
        hep.cms.label(ax=ax, label=args.label, data=False, rlabel=args.rlabel, loc=0, fontsize=18)
    else:
        ax.set_title("CMS Simulation %s" % args.label, loc="left", fontweight="bold")
        ax.set_title(args.rlabel, loc="right")


def save(fig, args, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(args.outdir, "%s.%s" % (name, ext)), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("  %s/%s.{png,pdf}" % (args.outdir, name))


def sr_box(ax):
    ax.plot([SR_M, 2000, 2000, SR_M, SR_M], [-SR_C, -SR_C, SR_C, SR_C, -SR_C], color=INK, lw=2, ls="--")
    ax.text(SR_M + 15, SR_C + 0.03, "gen SR", fontsize=14, color=INK)


def map_axes(ax):
    ax.set_xlabel("$m_{t\\bar{t}}^{gen}$ [GeV]")
    ax.set_ylabel("$\\cos\\theta^{*}_{gen}$")


def topo_text(t):
    return {"Merged": "boosted Merged", "Resolved": "boosted Resolved", "Combined": "Merged + Resolved"}.get(t, t)


# =================================================================================================================== #
#                                                      Figures                                                        #
# =================================================================================================================== #
def fig_dtilde_map(h, t, args, name, title, contour=True):
    xe, ye, z = to_np2(h, profile=True)
    fig, ax = plt.subplots(figsize=(11, 8.5))
    lo = min(np.nanmin(z), THRESHOLD - 0.05) if np.isfinite(z).any() else 0.
    hi = max(np.nanmax(z), THRESHOLD + 0.05) if np.isfinite(z).any() else 1.
    lo, hi = max(lo, args.zrange[0]), min(hi, args.zrange[1])
    mesh = ax.pcolormesh(xe, ye, z, cmap=CMAP_DTILDE, norm=TwoSlopeNorm(vmin=lo, vcenter=THRESHOLD, vmax=hi), shading="flat")
    cb = fig.colorbar(mesh, ax=ax, pad=0.02)
    cb.set_label("%s  (threshold 1/3)" % title)
    cb.ax.axhline(THRESHOLD, color=INK, lw=2)
    xc, yc = 0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1])
    if contour and np.isfinite(z).sum() > 4:
        ax.contour(xc, yc, np.where(np.isfinite(z), z, np.nan), levels=[THRESHOLD], colors=INK, linewidths=1.5)
    sr_box(ax)
    map_axes(ax)
    ax.text(0.02, 0.97, "reco SR, %s; empty: no reco-SR events" % topo_text(t), transform=ax.transAxes, fontsize=14, va="top")
    label(ax, args)
    save(fig, args, name)


def fig_events_map(h, t, args):
    xe, ye, z = to_np2(h)
    fig, ax = plt.subplots(figsize=(11, 8.5))
    tot = np.nansum(z)
    mesh = ax.pcolormesh(xe, ye, z / tot, cmap=CMAP_EVENTS, shading="flat",
                         norm=matplotlib.colors.LogNorm(vmin=max(np.nanmin(z / tot), 1e-5), vmax=np.nanmax(z / tot)))
    cb = fig.colorbar(mesh, ax=ax, pad=0.02)
    cb.set_label("fraction of reco-SR events per gen cell")
    sr_box(ax)
    map_axes(ax)
    xc, yc = 0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1])
    X, Y = np.meshgrid(xc, yc)
    in_sr = np.nansum(np.where((X > SR_M) & (np.abs(Y) < SR_C), z, 0.)) / tot
    ax.text(0.02, 0.97, "reco SR, %s\nfrom the gen SR: %.1f%%" % (topo_text(t), 100 * in_sr), transform=ax.transAxes,
            fontsize=14, va="top")
    label(ax, args)
    save(fig, args, "Events_map_recoSR_%s" % t)


def fig_dist(res, key, args, name, xlabel, vlines, stats):
    fig, ax = plt.subplots(figsize=(11, 8.5))
    for t, r in res.items():
        e, y = to_np1(r[key].GetValue())
        s = y.sum()
        if s <= 0:
            continue
        ax.stairs(y / s / np.diff(e), e, color=TOPO_COLORS.get(t, INK), lw=2.5 if t == "Combined" else 2,
                  ls="--" if t == "Combined" else "-", label="%s  %s" % (topo_text(t), stats(r)))
    for x, txt in vlines:
        ax.axvline(x, color=INK2, lw=1.5, ls=":")
        ax.text(x, 0.97, " " + txt, transform=ax.get_xaxis_transform(), va="top", fontsize=13, color=INK2)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("normalised to unit area")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.35)
    ax.legend(loc="upper right", fontsize=14)
    ax.text(0.02, 0.97, "reco SR, TTToSemiLeptonic", transform=ax.transAxes, fontsize=14, va="top")
    label(ax, args)
    save(fig, args, name)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--analysis-dir", required=True, help="Analysis output directory ({lep} is replaced)")
    p.add_argument("--channels", nargs="+", default=["muon", "electron"])
    p.add_argument("--year", default="UL18")
    p.add_argument("--pattern", default="uhh2.AnalysisModuleRunner.MC.TTToSemiLeptonic_{year}*.root")
    p.add_argument("--tree", default="AnalysisTree")
    p.add_argument("--topologies", nargs="+", default=["Merged", "Resolved"], choices=["Merged", "Resolved"])
    p.add_argument("--obs", default="cHel_P3n")
    p.add_argument("--prefactor", type=float, default=2., help="alpha = prefactor * <sign(Obs)> (2 for cHel_P3n)")
    p.add_argument("--dtilde-factor", type=float, default=2.5, help="D~ = factor * alpha")
    p.add_argument("--weight", default="eventweight", help="event-weight branch")
    p.add_argument("--map-binning", type=float, nargs=3, default=[68, 300, 2000], metavar=("N", "MIN", "MAX"),
                   help="gen m_tt binning of the maps (default: the strength map's)")
    p.add_argument("--cos-binning", type=float, nargs=3, default=[40, -1, 1], metavar=("N", "MIN", "MAX"))
    p.add_argument("--measured-rebin", type=int, nargs=2, default=[4, 2], metavar=("NX", "NY"))
    p.add_argument("--dtilde-bins", type=int, default=60)
    p.add_argument("--dtilde-range", type=float, nargs=2, default=[-1.0, 3.0])
    p.add_argument("--weight-bins", type=int, default=60)
    p.add_argument("--weight-range", type=float, nargs=2, default=[0.0, 3.0])
    p.add_argument("--nosc-down", action="store_true", help="also show the f = -1 weights")
    p.add_argument("--zrange", type=float, nargs=2, default=[-1.0, 3.0], help="clip of the D~ colour scale")
    p.add_argument("--threads", type=int, default=0, help="RDataFrame threads (0: off)")
    p.add_argument("--label", default="Internal")
    p.add_argument("--rlabel", default="UL18")
    p.add_argument("--outdir", default="plots_recoSRStrength")
    args = p.parse_args()

    if args.threads > 0:
        ROOT.EnableImplicitMT(args.threads)
    os.makedirs(args.outdir, exist_ok=True)
    setup()
    files = input_files(args)
    check_branches(files, args)
    print("%d files from %s" % (len(files), ", ".join(args.channels)))

    vec = ROOT.std.vector("string")()
    for f in files:
        vec.push_back(f)
    base = ROOT.RDataFrame(args.tree, vec).Filter("reco_region == 2 && gen_semilep == 1", "reco SR, gen l+jets")
    ax_m = (int(args.map_binning[0]), args.map_binning[1], args.map_binning[2])
    ax_c = (int(args.cos_binning[0]), args.cos_binning[1], args.cos_binning[2])
    res = {t: book(base.Filter(TOPO_CUT[t], t), args, ax_m, ax_c) for t in args.topologies}
    if len(args.topologies) > 1:
        res["Combined"] = book(base, args, ax_m, ax_c)

    for t, r in res.items():
        sw = r["sum_w"].GetValue()
        print("%-9s %8d events, sum of weights %.4g, <D~> %.3f, D~ > 1/3: %.1f%%" % (
            t, r["count"].GetValue(), sw, r["sum_wdt"].GetValue() / sw if sw else float("nan"),
            100 * r["sum_wthr"].GetValue() / sw if sw else float("nan")))
        fig_dtilde_map(r["dt"].GetValue(), t, args, "Dtilde_map_recoSR_%s" % t, "$\\tilde{D}$ (inclusive map)")
        fig_events_map(r["n"].GetValue(), t, args)
        meas = r["meas"].GetValue().Clone("meas_%s" % t)
        meas.Rebin2D(*args.measured_rebin)
        fig_dtilde_map(meas, t, args, "Dtilde_map_measured_%s" % t, "$\\tilde{D}$ measured on reco-SR events", contour=False)

    def dt_stats(r):
        sw = r["sum_w"].GetValue()
        return "<D~> %.2f, %.0f%% > 1/3" % (r["sum_wdt"].GetValue() / sw, 100 * r["sum_wthr"].GetValue() / sw) if sw else ""
    fig_dist(res, "dt1", args, "Dtilde_dist_recoSR", "per-event $\\tilde{D}$ = %g $\\alpha_{%s}$" % (args.dtilde_factor, args.obs.replace("_", "\\_")),
             [(THRESHOLD, "1/3")], dt_stats)

    def w_stats(key):
        def f(r):
            h = r[key].GetValue()
            return "mean %.3f, RMS %.3f" % (h.GetMean(), h.GetRMS())
        return f
    fig_dist(res, "wup", args, "NoSCweight_dist_recoSR", "NoSC weight, f = +1 (no spin correlation)", [(1., "SM")], w_stats("wup"))
    if args.nosc_down:
        fig_dist(res, "wdn", args, "NoSCweight_down_dist_recoSR", "NoSC weight, f = -1", [(1., "SM")], w_stats("wdn"))


if __name__ == "__main__":
    main()
