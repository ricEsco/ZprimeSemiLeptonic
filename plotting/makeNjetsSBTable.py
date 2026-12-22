"""
Yields and signal/background per jet multiplicity (reviewer request on the Njet dependence of the selection).

Reads the reco m_tt histograms per AK4 PUPPI jet multiplicity booked in ZprimeSemiLeptonicHists
    <region>_General/M_tt_Njet2, M_tt_Njet3, M_tt_Njet4, M_tt_Njet5plus      (Njet2 also holds the rare < 2 jet events)
and prints, per channel and region, one table with
    the yield of every stack group (plotConfig.STACK_GROUPS), signal S, background B, S/B, S/sqrt(B)
    signal     = TTToSemiLeptonic
    background = every other MC sample (ttbar dilepton and all-hadronic included)
Yields are integrals over the m_tt range [--mtt-min, --mtt-max] (default: everything, under/overflow included),
with the MC statistical uncertainty. The tables are also written as csv and markdown next to the cache file.

Usage:
    python3 makeNjetSBTable.py                                    # UL18, both channels, Chi2cut_PASS / Merged / Resolved
    python3 makeNjetSBTable.py --region Merged --mtt-min 800      # boosted part of the Merged region
    python3 makeNjetSBTable.py --data                             # add the data yield (not blinded: no cos theta* cut here)
"""
import argparse
import ctypes
import math
import os

import ROOT

import plotConfig as cfg
import plotUtils as pu

NJET_BINS = [("2", "M_tt_Njet2"), ("3", "M_tt_Njet3"), ("4", "M_tt_Njet4"), ("#geq5", "M_tt_Njet5plus")]
SIGNAL_PATTERN = "TTToSemiLeptonic"


def integral(h, mtt_min, mtt_max):
    """integral and stat. error over [mtt_min, mtt_max]; None -> under/overflow included"""
    if h is None:
        return 0., 0.
    ax = h.GetXaxis()
    lo = 0 if mtt_min is None else ax.FindBin(mtt_min + 1e-6)
    hi = h.GetNbinsX() + 1 if mtt_max is None else ax.FindBin(mtt_max - 1e-6)
    err = ctypes.c_double(0.)
    val = h.IntegralAndError(lo, hi, err)
    return val, err.value


def add(a, b):
    return a[0] + b[0], math.hypot(a[1], b[1])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--channel", nargs="*", default=cfg.CHANNELS, choices=cfg.CHANNELS)
    parser.add_argument("--year", default="UL18", choices=sorted(cfg.LUMI_PERIOD))
    parser.add_argument("--region", nargs="*", default=["Chi2cut_PASS", "Merged", "Resolved"],
                        help="Analysis folders <region>_General (also Merged_Chi2lt16, Merged_Chi2lt9, ...)")
    parser.add_argument("--mtt-min", type=float, default=None, help="lower m_tt edge of the yield [GeV]")
    parser.add_argument("--mtt-max", type=float, default=None, help="upper m_tt edge of the yield [GeV]")
    parser.add_argument("--data", action="store_true", help="add the data yield")
    parser.add_argument("--input-dir", default=None, help="default: plotConfig.ANALYSIS_DIR ({lep} is replaced)")
    parser.add_argument("--outdir", default=None, help="default: plotConfig.OUTPUT_DIR/NjetSBTable/<channel>")
    parser.add_argument("--rebuild", action="store_true", help="re-read the job outputs instead of the cache")
    args = parser.parse_args()

    cells = cfg.cells()
    signal_cells = [c for c, versions in cells.items() if all(v.startswith(SIGNAL_PATTERN) for v in versions)]
    if not signal_cells:
        raise RuntimeError("no %s sample in buildCombineInput.PROCESSES" % SIGNAL_PATTERN)
    group_labels = [label for label, _, _ in cfg.STACK_GROUPS]
    window = "m_tt in [%s, %s] GeV" % ("-inf" if args.mtt_min is None else "%g" % args.mtt_min,
                                       "inf" if args.mtt_max is None else "%g" % args.mtt_max)

    for lep in args.channel:
        indir = (args.input_dir or cfg.ANALYSIS_DIR).format(year=args.year, lep=lep)
        outdir = (args.outdir.format(lep=lep) if args.outdir else
                  os.path.join(cfg.OUTPUT_DIR.format(year=args.year), "NjetSBTable", lep))
        paths = ["%s_General/%s" % (r, n) for r in args.region for _, n in NJET_BINS]
        sources = [(indir, args.year, cells, "MC", paths)]
        if args.data:
            sources.append((indir, args.year, {"data": cfg.combine.DATA_SAMPLES[lep]}, "DATA", paths))
        hists = pu.cached(os.path.join(outdir, "cache_%s.root" % ("data" if args.data else "mc")), sources, args.rebuild)
        hists.setdefault("data", {})

        csv_lines, md_lines = [], []
        for region in args.region:
            # yields[row][njet] = (value, error)
            rows = {}
            for label, name in NJET_BINS:
                path = "%s_General/%s" % (region, name)
                if not any(path in hists.get(c, {}) for c in cells):
                    print("  %s: not found (re-run the Analysis with the M_tt_Njet histograms)" % path)
                    continue
                per_group = {g: (0., 0.) for g in group_labels}
                for c in cells:
                    per_group[cfg.cell_group(c)] = add(per_group[cfg.cell_group(c)],
                                                       integral(hists.get(c, {}).get(path), args.mtt_min, args.mtt_max))
                sig = (0., 0.)
                bkg = (0., 0.)
                for c in cells:
                    y = integral(hists.get(c, {}).get(path), args.mtt_min, args.mtt_max)
                    if c in signal_cells:
                        sig = add(sig, y)
                    else:
                        bkg = add(bkg, y)
                for g in group_labels:
                    rows.setdefault(g, {})[label] = per_group[g]
                rows.setdefault("S", {})[label] = sig
                rows.setdefault("B", {})[label] = bkg
                rows.setdefault("S+B", {})[label] = add(sig, bkg)
                if args.data:
                    rows.setdefault("Data", {})[label] = integral(hists["data"].get(path), args.mtt_min, args.mtt_max)
                rows.setdefault("S/B", {})[label] = (sig[0] / bkg[0] if bkg[0] > 0 else float("nan"), None)
                rows.setdefault("S/sqrt(B)", {})[label] = (sig[0] / math.sqrt(bkg[0]) if bkg[0] > 0 else float("nan"), None)
                rows.setdefault("S/(S+B)", {})[label] = (sig[0] / (sig[0] + bkg[0]) if sig[0] + bkg[0] > 0 else float("nan"), None)
            if not rows:
                continue

            njets = [l for l, _ in NJET_BINS if l in rows["S"]]
            plain = [l.replace("#geq", ">=") for l in njets]
            title = "%s %s, region %s, %s" % (args.year, lep, region, window)

            def fmt(v):
                val, err = v
                if err is None:
                    return "%.3f" % val
                return "%.1f +- %.1f" % (val, err)

            width = max(len(r) for r in rows) + 2
            print("\n" + title)
            print("%-*s" % (width, "Njet") + "".join("%22s" % p for p in plain))
            for r, vals in rows.items():
                if r in ("S", "S/B"):
                    print("-" * (width + 22 * len(plain)))
                print("%-*s" % (width, r.replace("#font[12]{l}", "l").replace("#bar{t}", "tbar"))
                      + "".join("%22s" % fmt(vals[n]) for n in njets))

            csv_lines.append("# " + title)
            csv_lines.append("row," + ",".join("Njet %s" % p for p in plain) + "," + ",".join("err Njet %s" % p for p in plain))
            md_lines += ["", "### " + title, "", "| | " + " | ".join("Njet %s" % p for p in plain) + " |",
                         "|---" * (len(plain) + 1) + "|"]
            for r, vals in rows.items():
                name = r.replace("#font[12]{l}", "l").replace("#bar{t}", "tbar")
                csv_lines.append(name + "," + ",".join("%g" % vals[n][0] for n in njets) + ","
                                 + ",".join("" if vals[n][1] is None else "%g" % vals[n][1] for n in njets))
                md_lines.append("| %s | %s |" % (name, " | ".join(fmt(vals[n]) for n in njets)))

        if csv_lines:
            os.makedirs(outdir, exist_ok=True)
            tag = "" if args.mtt_min is None and args.mtt_max is None else "_mtt%s-%s" % (
                "" if args.mtt_min is None else "%g" % args.mtt_min, "" if args.mtt_max is None else "%g" % args.mtt_max)
            base = os.path.join(outdir, "NjetSBTable_%s_%s%s" % (args.year, lep, tag))
            with open(base + ".csv", "w") as f:
                f.write("\n".join(csv_lines) + "\n")
            with open(base + ".md", "w") as f:
                f.write("\n".join(md_lines).lstrip() + "\n")
            print("\nwritten %s.csv and %s.md" % (base, base))


if __name__ == "__main__":
    main()
