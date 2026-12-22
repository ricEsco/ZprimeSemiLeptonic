"""
Stacked distributions of the fit observable exactly as Combine sees them: every histogram is read from the Combine input
written by systematics/buildCombineInput.py (one file per lepton channel and fit region), so the per-bin yields drawn
and printed here are the nominal templates and data_obs that enter the fit.

  SR  (UL18_<lep>_SR): cHel_P3n_Mtt800_Inf_cosThetaLT0p4   blinded: data_obs = sum of MC -> no data drawn
  SB  (UL18_<lep>_SB): cHel_P3n_Sideband                   unblinded: real data with data / MC

Input: the JSON summary next to each Combine input file (it records the ROOT file, the processes and the blinding):
    <input-dir>/<observable>_<region>_<YEAR>_<lep>_<tag>.json      (default input-dir: buildCombineInput.OUTPUT_DIR)
Output, per channel (or for both channels summed, --combine-channels):
    stacked plot with the MC stat. uncertainty (from the template bin errors) for SR and SB, pdf + png and one
    multi-page pdf, and a table of the per-process, per-bin yields (printed and written as csv)

--combine-channels: the full era. For each region, the templates of the muon and electron Combine inputs are added
process by process and bin by bin (MC stat. errors in quadrature), and data_obs likewise. These are the same numbers as
the sum of the two fit bins (UL18_muon_<tag> + UL18_electron_<tag>); the fit itself keeps the channels separate.

Usage:
    python3 plotCombineInput.py                                 # UL18, both channels, SR and SB
    python3 plotCombineInput.py --channel muon --tag SB --logy
    python3 plotCombineInput.py --input-dir /path/{lep}/fullSystematics/
    python3 plotCombineInput.py --combine-channels               # muon + electron summed, SR and SB
"""
import argparse
import ctypes
import json
import os

import ROOT

import plotConfig as cfg
import plotUtils as pu

combine = cfg.combine

# Combine process -> (legend label, colour), drawn bottom -> top; colours of the matching control-plot stack groups
PROCESS_STYLE = [
    ("TTbar",     "t#bar{t} (#font[12]{l}+jets)", "#EA3323"),
    ("TTTo2L2Nu", "t#bar{t} (2#font[12]{l})",     "#8C1A11"),
    ("ST",        "Single t",                     "#0000F5"),
    ("WJets",     "W+jets",                       "#75FB4C"),
    ("Others",    "Others",                       "#94A4A2"),   # t#bar{t} (had.), Drell-Yan, diboson, QCD
]
REGION_TEXT = {
    "SR": "Merged, SR: m_{t#bar{t}} > 800 GeV, |cos#theta*| < 0.4",
    "SB": "Merged, sideband",
}
X_TITLE = "cos#varphi^{(P3n)}_{lb}"


def summary_path(input_dir, region, year, lep, tag):
    obs = combine.FIT_REGIONS[tag]
    return os.path.join(input_dir.format(lep=lep, year=year), "%s_%s_%s_%s_%s.json" % (obs, region, year, lep, tag))


def read_templates(summary):
    """nominal template of every process and data_obs, as written in the Combine input"""
    f = ROOT.TFile.Open(summary["root_file"])
    if not f or f.IsZombie():
        raise RuntimeError("cannot open %s" % summary["root_file"])
    hists = {}
    for name in summary["processes"] + ["data_obs"]:
        h = f.Get(name)
        if not h:
            raise RuntimeError("%s not found in %s" % (name, summary["root_file"]))
        hists[name] = h.Clone("%s_%s" % (name, summary["bin"]))
        hists[name].SetDirectory(0)
    f.Close()
    return hists


def load(args, lep, tag):
    """JSON summary and templates of one channel and fit region, or (None, None) if the input does not exist"""
    path = summary_path(args.input_dir, args.region, args.year, lep, tag)
    if not os.path.exists(path):
        print("  %s %s: no Combine input summary %s (run buildCombineInput.py --tag %s)" % (lep, tag, path, tag))
        return None, None
    with open(path) as f:
        summary = json.load(f)
    return summary, read_templates(summary)


def combine_channels(loaded, tag):
    """sum of the templates and data_obs of several channels; summary of the sum (blinded if any input is blinded)"""
    summaries = [s for s, _ in loaded]
    procs = summaries[0]["processes"]
    for s in summaries[1:]:
        if s["processes"] != procs or s["observable"] != summaries[0]["observable"]:
            raise RuntimeError("%s and %s have different processes or observables" % (summaries[0]["bin"], s["bin"]))
    hists = {}
    for name in procs + ["data_obs"]:
        for _, h in loaded:
            if name not in hists:
                hists[name] = h[name].Clone("%s_combined_%s" % (name, tag))
                hists[name].SetDirectory(0)
            else:
                if not pu.same_axis(hists[name], h[name]):
                    raise RuntimeError("%s: different binning in the channels" % name)
                hists[name].Add(h[name])
    summary = {"bin": " + ".join(s["bin"] for s in summaries), "processes": procs, "observable": summaries[0]["observable"],
               "blinded": any(s.get("blinded", True) for s in summaries),
               "root_file": ", ".join(s["root_file"] for s in summaries)}
    return summary, hists


def yield_table(hists, processes, blinded, title):
    """per-bin and integrated yields (with MC stat. error) of every process, the total MC and data"""
    ref = hists[processes[0]]
    nb = ref.GetNbinsX()
    edges = ["[%.2f, %.2f]" % (ref.GetBinLowEdge(b), ref.GetBinLowEdge(b) + ref.GetBinWidth(b)) for b in range(1, nb + 1)]
    tot = ref.Clone("tot_table")
    tot.Reset()
    for p in processes:
        tot.Add(hists[p])
    rows = [(p, hists[p]) for p in processes] + [("Total MC", tot)]
    if not blinded:
        rows.append(("Data", hists["data_obs"]))

    def integral(h):
        e = ctypes.c_double(0.)
        val = h.IntegralAndError(1, nb, e)
        return val, e.value

    lines = [title, "%-10s" % "" + "".join("%18s" % e for e in edges) + "%20s" % "integral"]
    csv = ["process," + ",".join("bin%d %s" % (b + 1, edges[b]) for b in range(nb)) + ",integral,integral_err"]
    for name, h in rows:
        val, err = integral(h)
        cells = "".join("%18s" % ("%.1f +- %.1f" % (h.GetBinContent(b), h.GetBinError(b))
                                  if name != "Data" else "%.0f" % h.GetBinContent(b)) for b in range(1, nb + 1))
        lines.append("%-10s" % name + cells + "%20s" % ("%.1f +- %.1f" % (val, err) if name != "Data" else "%.0f" % val))
        csv.append(name + "," + ",".join("%g" % h.GetBinContent(b) for b in range(1, nb + 1)) + ",%g,%g" % (val, err))
    sig = integral(hists[combine.SIGNAL])[0]
    bkg = integral(tot)[0] - sig
    lines.append("S/B = %.3f   (S = %s, B = all other processes)" % (sig / bkg if bkg > 0 else float("nan"), combine.SIGNAL))
    if not blinded:
        d = integral(hists["data_obs"])[0]
        lines.append("Data / MC = %.4f" % (d / integral(tot)[0]))
    return lines, csv


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--channel", nargs="*", default=cfg.CHANNELS, choices=cfg.CHANNELS)
    parser.add_argument("--tag", nargs="*", default=["SR", "SB"], choices=sorted(combine.FIT_REGIONS))
    parser.add_argument("--year", default=combine.YEAR, choices=sorted(cfg.LUMI_PERIOD))
    parser.add_argument("--region", default="Merged", help="region of the Combine input (buildCombineInput.py --region)")
    parser.add_argument("--input-dir", default=combine.OUTPUT_DIR,
                        help="directory of the Combine inputs and their JSON summaries ({lep} is replaced)")
    parser.add_argument("--outdir", default=None, help="default: plotConfig.OUTPUT_DIR/CombineInput/<channel>")
    parser.add_argument("--combine-channels", action="store_true",
                        help="sum the selected channels (default both: the full era) instead of one plot per channel")
    parser.add_argument("--logy", action="store_true")
    parser.add_argument("--book-only", action="store_true", help="only write the multi-page pdf")
    args = parser.parse_args()

    pu.setup_style()
    # views: one per channel, or one with all selected channels summed
    views = [("combined", args.channel)] if args.combine_channels else [(lep, [lep]) for lep in args.channel]
    for view, leps in views:
        outdir = (args.outdir.format(lep=view) if args.outdir else
                  os.path.join(cfg.OUTPUT_DIR.format(year=args.year), "CombineInput", view))
        out = pu.Output(outdir, "CombineInput_%s_%s%s.pdf" % (args.year, view, "_logy" if args.logy else ""),
                        individual=not args.book_only)
        for tag in args.tag:
            loaded = [load(args, lep, tag) for lep in leps]
            if any(s is None for s, _ in loaded):
                continue
            if len(loaded) == 1:
                summary, hists = loaded[0]
                bin_label = summary["bin"]
                channel_label = cfg.CHANNEL_LABEL[leps[0]]
            else:
                summary, hists = combine_channels(loaded, tag)
                bin_label = "%s_combined_%s" % (args.year, tag)
                channel_label = "e/#mu+jets" if sorted(leps) == ["electron", "muon"] else " + ".join(cfg.CHANNEL_LABEL[l] for l in leps)
            processes = [p for p, _, _ in PROCESS_STYLE if p in summary["processes"]]
            processes += [p for p in summary["processes"] if p not in processes]   # any process without a style
            style = {p: (label, colour) for p, label, colour in PROCESS_STYLE}
            stack = [(style.get(p, (p, "#cccccc"))[0], style.get(p, (p, "#cccccc"))[1], hists[p]) for p in processes]
            blinded = summary.get("blinded", True)
            data = None if blinded else hists["data_obs"]

            text = ["%s, %s" % (channel_label, REGION_TEXT.get(tag, tag)),
                    "Combine input (%s)%s" % (bin_label if len(leps) == 1 else "sum of %d channels" % len(leps),
                                              ", blinded" if blinded else "")]
            c = ROOT.TCanvas("c_%s_%s" % (view, tag), "", 800, 800)
            keep = pu.draw_stack_plot(c, stack, data, X_TITLE, "Events / %.2g" % stack[0][2].GetBinWidth(1),
                                      args.logy, text, args.year)
            name = "%s_%s_%s%s" % (summary["observable"], bin_label, args.region, "_logy" if args.logy else "")
            out.save(c, name, keep=(c, keep))

            title = "\n%s %s, bin %s, observable %s (%s)\n  file: %s" % (
                args.year, view, summary["bin"], summary["observable"], "blinded" if blinded else "unblinded", summary["root_file"])
            lines, csv = yield_table(hists, processes, blinded, title)
            print("\n".join(lines))
            os.makedirs(outdir, exist_ok=True)
            with open(os.path.join(outdir, "yields_%s.csv" % bin_label), "w") as f:
                f.write("\n".join(csv) + "\n")
        out.close()


if __name__ == "__main__":
    main()
