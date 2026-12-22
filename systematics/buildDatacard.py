#!/usr/bin/env python3
"""
Write the Combine datacard for one lepton channel from the JSON summary produced by buildCombineInput.py,
so the datacard always lists exactly the shape variations that exist in the ROOT file.

  - rate uncertainties (lnN): luminosity and cross sections (configured below)
  - shape uncertainties: every <process>_<nuisance>Up/Down template written by buildCombineInput.py
  - NoSC_f (POI, gen SR) and NoSC_f_SB (gen sideband): signal-shape parameters, unconstrained: type shapeU
    (same vertical morphing as 'shape', flat constraint term). NOT 'shape' + 'flatParam': Combine creates the unit-Gaussian
    constraint for every 'shape' line and flatParam does not remove it (ModelTools.py). shapeU creates the parameter with
    range [-1, 1]; the run_*.sh scripts widen it with --setParameterRanges.
  - autoMCStats for the MC statistical uncertainty
  - nuisance groups (GROUPS below), e.g. for the stat/syst breakdown of the likelihood scan (--freezeNuisanceGroups);
    the autoMCStats parameters form Combine's automatic group "autoMCStats"

usage: python3 buildDatacard.py <summary.json> [--output datacard.txt]
"""
import argparse
import json
import os
import re


# =================================================================================================================== #
#                                                    Configuration                                                    #
# =================================================================================================================== #
# rate (lnN) uncertainties: {nuisance: {process: value}}, processes not listed get "-"
LNN = {
    "lumi_13TeV_15161718_I": {"TTbar": 1.0084, "ST": 1.0084, "WJets": 1.0084, "TTTo2L2Nu": 1.0084, "Others": 1.0084},
    "xsec_ttbar":            {"TTbar": 1.05},
    "xsec_ST":               {"ST": 1.20},
    "xsec_WJets":            {"WJets": 1.20},
    "xsec_TTTo2L2Nu":        {"TTTo2L2Nu": 1.20},
    "xsec_Others":           {"Others": 1.20},
}
UNCONSTRAINED_SHAPES = ["NoSC_f", "NoSC_f_SB"]   # written as shapeU (no Gaussian constraint)

# Nuisance groups, written as "<name> group = <nuisances>": name -> (include regexes, exclude regexes), matched against
# every lnN and shape nuisance of the card; empty groups are not written. combineCards.py merges groups of the same name.
# Default breakdown (runBlindedResults.sh step 9): freeze "syst", then also Combine's "autoMCStats" -> what is left is the
# data statistics, including NoSC_f_SB, which is measured from the sideband data like a floating normalisation.
GROUPS = {
    "syst":     ([r".*"], [r"^NoSC_f$", r"^NoSC_f_SB$"]),   # every systematic uncertainty (experimental, theory, lumi, xsec)
    "sideband": ([r"^NoSC_f_SB$"], []),                   # gen-sideband spin correlation, to split it off the data stat.
    # finer splits for the breakdown, e.g. (then freeze e.g. theory:exp:autoMCStats):
    # "theory": ([r"^(muR|muF|isr|fsr)_", r"^pdf$", r"^nnloQCD$", r"^ewk$", r"^xsec_"], []),
    # "exp":    ([r".*"], [r"^NoSC_f", r"^(muR|muF|isr|fsr)_", r"^pdf$", r"^nnloQCD$", r"^ewk$", r"^xsec_"]),
}
AUTO_MC_STATS = 0          # autoMCStats threshold

NAME_W, TYPE_W, COL_W = 30, 10, 20   # column widths (40 characters before the first process column)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("summary", help="JSON summary written by buildCombineInput.py")
    parser.add_argument("--output", default=None, help="datacard path (default: next to the ROOT file)")
    args = parser.parse_args()

    with open(args.summary) as f:
        s = json.load(f)
    procs, bin_name, root_file = s["processes"], s["bin"], s["root_file"]
    tag = s.get("tag")   # SR / SB (summaries written before the tag existed have none)
    card_name = "%s%s_%s_datacard.txt" % (s["year"], s["channel"], tag) if tag else "%s%s_datacard.txt" % (s["year"], s["channel"])
    out_path = args.output or os.path.join(os.path.dirname(root_file), card_name)
    # signal first (process id 0), backgrounds > 0
    procs = [s["signal"]] + [p for p in procs if p != s["signal"]]

    # all shape nuisances, in first-seen order
    shape_nuisances = []
    for p in procs:
        for n in s["shapes"][p]:
            if n not in shape_nuisances:
                shape_nuisances.append(n)

    sep = "-" * 150
    lines = ["# Created using buildDatacard.py from %s" % os.path.basename(args.summary),
             "# %s, %s region%s, observable %s, %s" % (bin_name, s["region"], " (%s)" % tag if tag else "", s["observable"],
                                                    "BLINDED (data_obs = sum of MC)" if s["blinded"] else "UNBLINDED"),
             "imax 1   (number of bins/channels)",
             "jmax %d   (number of backgrounds)" % (len(procs) - 1),
             "kmax *   (number of nuisance parameters)",
             sep,
             "%-40s%s     %s     $PROCESS     $PROCESS_$SYSTEMATIC" % ("shapes *", bin_name, root_file),
             "%-40s%s     %s     data_obs" % ("shapes data_obs", bin_name, root_file),
             sep,
             "%-40s%s" % ("bin", bin_name),
             "%-40s%s" % ("observation", -1),
             sep]
    lines.append("%-40s" % "bin" + "".join("%-*s" % (COL_W, bin_name) for _ in procs))
    lines.append("%-40s" % "process" + "".join("%-*s" % (COL_W, p) for p in procs))
    lines.append("%-40s" % "process" + "".join("%-*s" % (COL_W, i) for i in range(len(procs))))
    lines.append("%-40s" % "rate" + "".join("%-*s" % (COL_W, -1) for _ in procs))
    lines.append(sep)

    for nuis, values in LNN.items():
        lines.append("%-*s%-*s" % (NAME_W, nuis, TYPE_W, "lnN") + "".join("%-*s" % (COL_W, values.get(p, "-")) for p in procs))
    for nuis in shape_nuisances:
        kind = "shapeU" if nuis in UNCONSTRAINED_SHAPES else "shape"
        lines.append("%-*s%-*s" % (NAME_W, nuis, TYPE_W, kind) + "".join("%-*s" % (COL_W, 1 if nuis in s["shapes"][p] else "-") for p in procs))

    lines.append("")
    lines.append("%-*s%s" % (NAME_W, bin_name, "autoMCStats %d" % AUTO_MC_STATS))

    # ---- nuisance groups
    all_nuisances = list(LNN) + shape_nuisances
    written_groups = {}
    for gname, (include, exclude) in GROUPS.items():
        members = [n for n in all_nuisances
                   if any(re.search(r, n) for r in include) and not any(re.search(r, n) for r in exclude)]
        if members:
            lines.append("%-*s%s %s" % (NAME_W, gname, "group =", " ".join(members)))
            written_groups[gname] = len(members)

    with open(out_path, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("Datacard written to: %s  (%d lnN, %d shape nuisances)" % (out_path, len(LNN), len(shape_nuisances)))
    print("groups: %s (+ autoMCStats)" % ", ".join("%s (%d)" % kv for kv in written_groups.items()))


if __name__ == "__main__":
    main()
