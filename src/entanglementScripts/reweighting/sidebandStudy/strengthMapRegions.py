"""
Event counts and entanglement homogeneity of phase-space regions of a strength map (TProfile2D in m_tt x cos theta*).

Regions (defaults from the SR-migration proposal; edges must fall on bin edges of the map):
    SR   m_tt > 800 GeV and |cos theta*| < 0.4
    SB1  not SR, m_tt > 500 GeV and |cos theta*| < 0.8
    SB2  everything else (incl. the under/overflow in m_tt)
A bin is assigned by its centre (m_tt overflow: lower edge = map maximum, underflow: SB2).

For each region:
    sum of weights   sum over bins of GetBinEntries = sum of the gen weights filled (the map is filled with
                     Fill(m_tt, cos, prefactor * sign(Obs), genweight), see strength_map.py)
    N_eff            (sum w)^2 / sum w^2 = equivalent number of unweighted MC events
    fraction         of the total sum of weights in the map
    <alpha>, <D~>    weighted mean of the bin means, D~ = alpha / (kappa_l kappa_b), default factor 2.5
    spread of D~     weighted RMS of the bin D~ around <D~> ("observed"), the part expected from the bin statistical
                     errors, and the intrinsic part sqrt(observed^2 - statistical^2): how constant D~ is in the region
    D~ > 1/3         fraction of the region's weight in bins above the entanglement threshold
These are GEN-LEVEL numbers of the inclusive sample (no selection): they measure where the events are generated and how
homogeneous D~ is, not the reco-level yields in Merged.

Usage:
    python3 strengthMapRegions.py StrengthMaps_UL18.root
    python3 strengthMapRegions.py StrengthMaps_UL18.root --obs cHel_P3n --sr 800 0.4 --sb1 500 0.8 --rebin 4 2
"""
import argparse
import math

import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)


def region_of(m, c, sr, sb1):
    if m > sr[0] and abs(c) < sr[1]:
        return "SR"
    if m > sb1[0] and abs(c) < sb1[1]:
        return "SB1"
    return "SB2"


def check_edge(axis, value, name):
    """a region edge must be a bin edge, otherwise bins are split between regions"""
    for b in range(1, axis.GetNbins() + 2):
        if abs(axis.GetBinLowEdge(b) - value) < 1e-6:
            return
    print("WARNING: %s edge %g is not a bin edge of the map: bins are assigned by their centre" % (name, value))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("file", help="strength-map ROOT file, e.g. StrengthMaps_UL18.root")
    p.add_argument("--folder", default="StrengthMaps")
    p.add_argument("--obs", default="cHel_P3n", help="map alpha_<obs>")
    p.add_argument("--sr", type=float, nargs=2, default=[800., 0.4], metavar=("MTT_MIN", "COS_MAX"))
    p.add_argument("--sb1", type=float, nargs=2, default=[500., 0.8], metavar=("MTT_MIN", "COS_MAX"))
    p.add_argument("--dtilde-factor", type=float, default=2.5, help="D~ = factor * alpha, 1 / (kappa_l kappa_b)")
    p.add_argument("--rebin", type=int, nargs=2, default=[1, 1], metavar=("NX", "NY"),
                   help="merge bins before computing the spread (e.g. 4 2 = 100 GeV x 0.1, like a coarse map)")
    args = p.parse_args()

    f = ROOT.TFile.Open(args.file)
    prof = f.Get("%s/alpha_%s" % (args.folder, args.obs)) if f else None
    if not prof:
        raise SystemExit("no %s/alpha_%s in %s" % (args.folder, args.obs, args.file))
    prof = prof.Clone("map")
    f.Close()
    if args.rebin != [1, 1]:
        prof = prof.Rebin2D(args.rebin[0], args.rebin[1], "map_rebinned")   # TProfile2D: merges the entries properly
    ax, ay = prof.GetXaxis(), prof.GetYaxis()
    for v, a, n in ((args.sr[0], ax, "SR m_tt"), (args.sb1[0], ax, "SB1 m_tt"), (args.sr[1], ay, "SR |cos|"),
                    (args.sb1[1], ay, "SB1 |cos|"), (-args.sr[1], ay, "SR -|cos|"), (-args.sb1[1], ay, "SB1 -|cos|")):
        check_edge(a, v, n)

    acc = {r: {"w": 0., "w2": 0., "wa": 0., "bins": []} for r in ("SR", "SB1", "SB2")}
    for ix in range(0, prof.GetNbinsX() + 2):
        if ix == 0:
            m = ax.GetXmin() - 1.                      # underflow -> SB2
        elif ix == prof.GetNbinsX() + 1:
            m = ax.GetXmax() + 1.                      # overflow (m_tt above the map range)
        else:
            m = ax.GetBinCenter(ix)
        for iy in range(1, prof.GetNbinsY() + 1):
            b = prof.GetBin(ix, iy)
            w = prof.GetBinEntries(b)                  # sum of weights
            if w <= 0:
                continue
            neff = prof.GetBinEffectiveEntries(b)      # (sum w)^2 / sum w^2
            a = prof.GetBinContent(b)                  # mean = alpha
            ea = prof.GetBinError(b)                   # error of the mean
            r = acc[region_of(m, ay.GetBinCenter(iy), args.sr, args.sb1)]
            r["w"] += w
            r["w2"] += w * w / neff if neff > 0 else w * w   # sum w^2 of the bin
            r["wa"] += w * a
            r["bins"].append((w, a, ea))

    k = args.dtilde_factor
    total = sum(r["w"] for r in acc.values())
    nx = prof.GetXaxis().GetBinWidth(1)
    ny = prof.GetYaxis().GetBinWidth(1)
    print("map %s/alpha_%s in %s (bins %.0f GeV x %.2f), D~ = %.2f alpha" % (args.folder, args.obs, args.file, nx, ny, k))
    print("SR : m_tt > %g GeV, |cos| < %g;  SB1: not SR, m_tt > %g GeV, |cos| < %g;  SB2: everything else\n"
          % (args.sr[0], args.sr[1], args.sb1[0], args.sb1[1]))
    head = "%-4s %6s %14s %12s %9s %9s %9s   %9s %9s %10s %10s"
    print(head % ("", "bins", "sum of weights", "N_eff", "fraction", "<alpha>", "<D~>", "RMS(D~)", "stat.", "intrinsic", "D~ > 1/3"))
    for name, r in acc.items():
        if r["w"] <= 0:
            print("%-4s  empty" % name)
            continue
        neff = r["w"] ** 2 / r["w2"] if r["w2"] > 0 else 0.
        mean_a = r["wa"] / r["w"]
        mean_d = k * mean_a
        # weighted spread of the bin D~ values, and the part expected from the bin errors alone
        var_obs = sum(w * (k * a - mean_d) ** 2 for w, a, _ in r["bins"]) / r["w"]
        var_stat = sum(w * (k * e) ** 2 for w, _, e in r["bins"]) / r["w"]
        intrinsic = math.sqrt(max(var_obs - var_stat, 0.))
        above = sum(w for w, a, _ in r["bins"] if k * a > 1. / 3.) / r["w"]
        print("%-4s %6d %14.4g %12.0f %9.3f %+9.4f %+9.4f   %9.4f %9.4f %10.4f %10.3f"
              % (name, len(r["bins"]), r["w"], neff, r["w"] / total, mean_a, mean_d, math.sqrt(var_obs),
                 math.sqrt(var_stat), intrinsic, above))
    print("\nRMS(D~): spread of the bin D~ values in the region (weighted); stat.: the part expected from the bin errors;")
    print("intrinsic = sqrt(RMS^2 - stat^2): how much D~ really varies inside the region. Gen level, inclusive sample.")


if __name__ == "__main__":
    main()
