#!/usr/bin/env python3
"""
Short text summaries of the Combine outputs produced by runBlindedResults.sh (one subcommand per step).

  significance  step 4: expected significance lines from the run_expectedSensitivitySignificance.sh log
  scan          step 5: best fit and 68% / 95% intervals of the POI from the grid-scan output
  impacts       step 6: POI fit and the nuisances ranked by impact, from the Impacts JSON
  pulls         step 7: pull mean / width for each injected value, from the plot_FitDiagnostic_Pullplot.py output
  sideband      step 8: NoSC_f_SB on sideband data, largest nuisance pulls, goodness of fit (NoSC_f frozen, never shown)
  breakdown     step 9: 68% widths of the cumulative group-frozen scans and the quadrature breakdown (e.g. syst / MC stat / stat)
  gof           step 10: saturated goodness of fit of the signal region on data: test statistic, toys, p-value

usage: python3 summarizeCombineResults.py <subcommand> [options] --out summary.txt
"""
import argparse
import json
import math
import re


def write(path, lines):
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


# =================================================================================================================== #
#                                                    Step 4                                                           #
# =================================================================================================================== #
def significance(args):
    with open(args.log) as f:
        log = f.read().splitlines()
    keep = [l.strip() for l in log if "closest scanned point" in l or "Expected significance" in l]
    lines = ["Expected significance (Asimov, r frozen to 1)", "-" * 60]
    lines += keep if keep else ["!! no significance found in %s" % args.log]
    write(args.out, lines)


# =================================================================================================================== #
#                                                    Step 5                                                           #
# =================================================================================================================== #
def crossing(points, i_min, level, step):
    """walk from the minimum (step -1: left, +1: right) and interpolate where 2*deltaNLL crosses level"""
    i = i_min
    while 0 <= i + step < len(points):
        (x0, q0), (x1, q1) = points[i], points[i + step]
        if q0 < level <= q1:
            return x0 + (level - q0) * (x1 - x0) / (q1 - q0)
        i += step
    return None


def scan(args):
    import ROOT
    f = ROOT.TFile.Open(args.file)
    t = f.Get("limit")
    pts = {}
    for e in t:
        if e.quantileExpected == -1:  # best-fit row written by MultiDimFit before the grid points
            continue
        pts[round(getattr(e, args.poi), 10)] = 2 * e.deltaNLL
    f.Close()
    points = sorted(pts.items())
    i_min = min(range(len(points)), key=lambda i: points[i][1])
    best = points[i_min][0]
    fmt = lambda x: ("%+.4f" % x) if x is not None else "beyond scan range"

    lines = ["Likelihood scan of %s (%s)" % (args.poi, args.file), "-" * 60,
             "scanned points          : %d on [%.3f, %.3f]" % (len(points), points[0][0], points[-1][0]),
             "best fit                : %+.4f" % best]
    for label, level in (("68% CL (2dNLL = 1.00)", 1.0), ("95% CL (2dNLL = 3.84)", 3.84)):
        lo, hi = crossing(points, i_min, level, -1), crossing(points, i_min, level, +1)
        lines.append("%-24s: [%s, %s]" % (label, fmt(lo), fmt(hi)))
        if label.startswith("68") and lo is not None and hi is not None:
            lines.append("%-24s: %s = %.4f  -%.4f / +%.4f" % ("result", args.poi, best, best - lo, hi - best))
    for x in args.at:
        near = min(points, key=lambda p: abs(p[0] - x))
        lines.append("%-24s: %.4f  (nearest point %+.4f, sqrt = %.3f sigma)" % ("2dNLL at %s = %g" % (args.poi, x), near[1], near[0], math.sqrt(max(near[1], 0.))))
    write(args.out, lines)


# =================================================================================================================== #
#                                                    Step 6                                                           #
# =================================================================================================================== #
def impacts(args):
    with open(args.json) as f:
        d = json.load(f)
    poi = next(p for p in d["POIs"] if p["name"] == args.poi)
    lo, c, hi = poi["fit"]
    lines = ["Impacts on %s (%s)" % (args.poi, args.json), "-" * 100,
             "POI fit: %s = %.4f  -%.4f / +%.4f" % (args.poi, c, c - lo, hi - c),
             "%d nuisance parameters, ranked by |impact| (top %d):" % (len(d["params"]), args.top), "",
             "%4s  %-40s %-14s %8s %11s %10s %10s" % ("rank", "nuisance", "type", "pull", "constraint", "impact-", "impact+")]
    params = sorted(d["params"], key=lambda p: -abs(p.get("impact_" + args.poi, 0.)))
    for i, p in enumerate(params[:args.top]):
        plo, pc, phi = p["fit"]
        ilo, ic, ihi = p[args.poi]
        pull, constr = "-", "-"
        pre = p.get("prefit")
        if p.get("type") == "Gaussian" and pre and pre[2] > pre[0]:
            width = 0.5 * (pre[2] - pre[0])
            pull = "%+.3f" % ((pc - pre[1]) / width)
            constr = "%.3f" % (0.5 * (phi - plo) / width)
        lines.append("%4d  %-40s %-14s %8s %11s %+10.4f %+10.4f" % (i + 1, p["name"], p.get("type", "?"), pull, constr, ilo - ic, ihi - ic))
    lines += ["", "pull = (postfit - prefit) / prefit width, constraint = postfit width / prefit width (Asimov: pulls ~0)"]
    write(args.out, lines)


# =================================================================================================================== #
#                                                    Step 7                                                           #
# =================================================================================================================== #
def pulls(args):
    with open(args.log) as f:
        log = f.read()
    rx = re.compile(r"Plot saved to: (\S+)\s+Total converged toys analyzed: (\d+)\s+"
                    r"Pull Mean: (\S+) \+/- (\S+)\s+Pull Sigma: (\S+) \+/- (\S+)")
    lines = ["Pull study (FitDiagnostics, %d toys per injected value)" % args.ntoys, "-" * 100,
             "%8s %10s %10s %20s %20s   %s" % ("f_true", "converged", "fraction", "pull mean", "pull sigma", "check")]
    found = rx.findall(log)
    for plot, n, m, me, s, se in found:
        f_true = plot.split("_f_")[-1].rsplit(".", 1)[0].replace("p", ".")
        n, m, me, s, se = int(n), float(m), float(me), float(s), float(se)
        ok = abs(m) < 2 * me and abs(s - 1) < 2 * se   # within 2 standard errors of a unit Gaussian
        lines.append("%8s %10d %10.3f %20s %20s   %s" % (f_true, n, n / float(args.ntoys), "%+.4f +/- %.4f" % (m, me),
                                                       "%.4f +/- %.4f" % (s, se), "ok" if ok else "CHECK (> 2 s.e. from 0 / 1)"))
        lines.append("%8s plot: %s" % ("", plot))
    if not found:
        lines.append("!! no pull results found in %s" % args.log)
    write(args.out, lines)


# =================================================================================================================== #
#                                                    Step 8                                                           #
# =================================================================================================================== #
def sideband(args):
    lines = ["Fit to sideband data (SR masked, NoSC_f frozen at 0)", "-" * 100]

    # NoSC_f_SB: MultiDimFit --algo singles prints "NoSC_f_SB :   +0.123   -0.456/+0.789 (68%)"
    with open(args.log) as f:
        log = f.read()
    m = re.search(r"^\s*NoSC_f_SB\s*:\s*([+-]?[\d.eE+-]+)\s+([+-][\d.eE+-]+)/([+-][\d.eE+-]+)", log, re.M)
    lines.append("NoSC_f_SB (sideband data) : %s" % ("%+.4f  %s / %s (68%% CL)" % (float(m.group(1)), m.group(2), m.group(3))
                                                    if m else "!! not found in %s" % args.log))

    # nuisance pulls from fit_s (Combine's constrained nuisances are unit Gaussians: pull = value, constraint = error)
    import ROOT
    f = ROOT.TFile.Open(args.fitdiag)
    fit = f.Get("fit_s") if f and not f.IsZombie() else None
    if not fit:
        lines.append("!! no fit_s in %s" % args.fitdiag)
    else:
        lines.append("FitDiagnostics fit_s      : status %d, covariance quality %d" % (fit.status(), fit.covQual()))
        pars = fit.floatParsFinal()
        nuis, mcstat = [], []
        for i in range(pars.getSize()):
            p = pars.at(i)
            name = p.GetName()
            if name in ("NoSC_f_SB", "NoSC_f", "r") or name.startswith("mask_"):
                continue
            (mcstat if name.startswith("prop_") else nuis).append((name, p.getVal(), p.getError()))
        lines.append("constrained nuisances     : %d (+ %d autoMCStats); |pull| > 1: %d, > 2: %d; autoMCStats |pull| > 2: %d"
                     % (len(nuis), len(mcstat), sum(abs(v) > 1 for _, v, _ in nuis), sum(abs(v) > 2 for _, v, _ in nuis),
                        sum(abs(v) > 2 for _, v, _ in mcstat)))
        lines += ["", "largest pulls (top %d):" % args.top, "%4s  %-40s %8s %11s" % ("rank", "nuisance", "pull", "constraint")]
        for i, (name, v, e) in enumerate(sorted(nuis, key=lambda x: -abs(x[1]))[:args.top]):
            lines.append("%4d  %-40s %+8.3f %11.3f" % (i + 1, name, v, e))
    if f:
        f.Close()

    # saturated goodness of fit: p-value = fraction of toys with a test statistic >= the data value
    if args.gof_toys > 0:
        lines += [""] + gof_lines("higgsCombine.SidebandGoF_data.GoodnessOfFit.mH120.root",
                                  "higgsCombine.SidebandGoF_toys.GoodnessOfFit.mH120.*.root")
    write(args.out, lines)


def gof_lines(data_file, toys_glob):
    """saturated GoF: data test statistic, number of toys, toy mean, p-value = fraction of toys >= data"""
    import glob
    import ROOT

    def values(pattern):
        out = []
        for fn in sorted(glob.glob(pattern)):
            g = ROOT.TFile.Open(fn)
            t = g.Get("limit") if g else None
            if t:
                out += [e.limit for e in t]
            if g:
                g.Close()
        return out
    data, toys = values(data_file), values(toys_glob)
    if not (data and toys):
        return ["!! goodness-of-fit outputs not found (%s, %s)" % (data_file, toys_glob)]
    p = sum(t >= data[0] for t in toys) / float(len(toys))
    return ["goodness of fit (saturated): data %.3f, %d toys (mean %.3f), p-value %.3f"
            % (data[0], len(toys), sum(toys) / len(toys), p)]


# =================================================================================================================== #
#                                                    Step 9                                                           #
# =================================================================================================================== #
def half_width(path, poi):
    """68% CL half width (2 dNLL = 1) of a grid scan"""
    import ROOT
    f = ROOT.TFile.Open(path)
    pts = {}
    for e in f.Get("limit"):
        if e.quantileExpected == -1:
            continue
        pts[round(getattr(e, poi), 10)] = 2 * e.deltaNLL
    f.Close()
    points = sorted(pts.items())
    i_min = min(range(len(points)), key=lambda i: points[i][1])
    lo, hi = crossing(points, i_min, 1.0, -1), crossing(points, i_min, 1.0, +1)
    if lo is None or hi is None:
        return None
    return 0.5 * (hi - lo)


def breakdown(args):
    widths = [half_width(f, args.poi) for f in [args.main] + args.scans]
    labels = ["total"] + ["freeze %s" % g for g in args.frozen]
    lines = ["Uncertainty breakdown of %s (groups frozen cumulatively)" % args.poi, "-" * 70]
    for lab, w in zip(labels, widths):
        lines.append("%-40s 68%% half width %s" % (lab, "%.4f" % w if w is not None else "beyond scan range"))
    if all(w is not None for w in widths):
        lines += ["", "breakdown (quadrature differences of consecutive scans):"]
        comps = [(args.components[i], math.sqrt(max(widths[i] ** 2 - widths[i + 1] ** 2, 0.))) for i in range(len(args.scans))]
        comps.append((args.components[-1], widths[-1]))
        for name, v in comps:
            lines.append("  %-12s %.4f   (%5.1f%% of the variance)" % (name, v, 100 * v ** 2 / widths[0] ** 2))
        lines.append("  %-12s %.4f   = sqrt(sum of squares)" % ("total", widths[0]))
    write(args.out, lines)


# =================================================================================================================== #
#                                                    Step 10                                                          #
# =================================================================================================================== #
def gof(args):
    lines = ["Goodness of fit of the signal region on data (saturated; fit: all bins, test statistic: %s)" % args.evaluated,
             "-" * 100] + gof_lines(args.data, args.toys)
    write(args.out, lines)


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("significance"); p.add_argument("--log", required=True)
    p = sub.add_parser("scan"); p.add_argument("--file", required=True); p.add_argument("--poi", default="NoSC_f")
    p.add_argument("--at", type=float, nargs="*", default=[1.0], help="also report 2*deltaNLL at these POI values")
    p = sub.add_parser("impacts"); p.add_argument("--json", required=True); p.add_argument("--poi", default="NoSC_f")
    p.add_argument("--top", type=int, default=20)
    p = sub.add_parser("pulls"); p.add_argument("--log", required=True); p.add_argument("--ntoys", type=int, default=1000)
    p = sub.add_parser("sideband"); p.add_argument("--log", required=True); p.add_argument("--fitdiag", required=True)
    p.add_argument("--gof-toys", type=int, default=0); p.add_argument("--top", type=int, default=15)
    p = sub.add_parser("breakdown"); p.add_argument("--main", required=True); p.add_argument("--scans", nargs="+", required=True)
    p.add_argument("--frozen", nargs="+", required=True, help="cumulative frozen groups of each scan (labels)")
    p.add_argument("--components", nargs="+", required=True, help="one name per scan + 1, e.g. Syst 'MC stat' Stat")
    p.add_argument("--poi", default="NoSC_f")
    p = sub.add_parser("gof"); p.add_argument("--data", required=True); p.add_argument("--toys", required=True)
    p.add_argument("--evaluated", default="SR bins")
    for s in sub.choices.values():
        s.add_argument("--out", required=True)
    args = parser.parse_args()
    {"significance": significance, "scan": scan, "impacts": impacts, "pulls": pulls, "sideband": sideband,
     "breakdown": breakdown, "gof": gof}[args.cmd](args)


if __name__ == "__main__":
    main()
