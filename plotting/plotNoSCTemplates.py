"""
Nominal signal template and its spin-correlation (NoSC) variations, as written in the Combine input by
systematics/buildCombineInput.py, for the two reweighting schemes:

  option (a)  NoSC_f (POI) up/down: only events generated in the gen SR are reweighted; NoSC_f_SB frozen at 0
  option (b)  NoSC_f up/down        (gen-SR events reweighted, f_SB = 0)      -- identical to option (a)'s templates
              NoSC_f_SB up/down     (gen-sideband events reweighted, f = 0)
              --show-sum: both moved together, nominal + dSR + dSB (f = f_SB = +-1), exact since the model is linear

  up = f = +1 (no spin correlation), down = f = -1 (doubled spin correlation), for the reweighted events.

For every template the entanglement proxy is extracted from the 2-bin (forward-backward) asymmetry of the observable,
    A = (N(x > 0) - N(x < 0)) / (N(x > 0) + N(x < 0)),     D~ = 5 A      (alpha_l * alpha_b = 0.4, A = alpha_l alpha_b D~ / 2)
with the MC stat. uncertainty of the nominal template (the variations are reweighted copies of the same events).

Input: the TTbar templates of the Combine input of each channel and fit region (found through the JSON summary):
    TTbar, TTbar_NoSC_fUp/Down, TTbar_NoSC_f_SBUp/Down
Output, per channel (or both channels summed, --combine-channels): one page per region and option, pdf + png and one
multi-page pdf, and the table of A and D~ for every template (printed and written as csv).

Usage:
    python3 plotNoSCTemplates.py                          # UL18, both channels, SR and SB
    python3 plotNoSCTemplates.py --combine-channels --show-sum
    python3 plotNoSCTemplates.py --input-dir /path/{lep}/fullSystematics/
"""
import argparse
import json
import math
import os

import ROOT

import CMS_lumi
import plotConfig as cfg
import plotUtils as pu
from plotCombineInput import REGION_TEXT, X_TITLE, summary_path

combine = cfg.combine
SIGNAL = combine.SIGNAL
D_FROM_A = 5.0   # D~ = 5 A  (alpha_l = 1, alpha_b = 0.4)

# template key -> (histogram name in the Combine input, legend label, colour, line style)
TEMPLATES = {
    "nominal":   (SIGNAL,                          "Nominal",                     "#000000", 1),
    "f_up":      (SIGNAL + "_NoSC_fUp",            "f = +1",                      "#5790fc", 1),
    "f_down":    (SIGNAL + "_NoSC_fDown",          "f = #minus1",                 "#e42536", 1),
    "fSB_up":    (SIGNAL + "_NoSC_f_SBUp",         "f_{SB} = +1",                 "#7a21dd", 2),
    "fSB_down":  (SIGNAL + "_NoSC_f_SBDown",       "f_{SB} = #minus1",            "#f89c20", 2),
    "sum_up":    (None,                            "f = f_{SB} = +1",             "#3f90da", 3),
    "sum_down":  (None,                            "f = f_{SB} = #minus1",        "#bd1f01", 3),
}
OPTIONS = {
    "a": ("option (a): gen-SR events reweighted (f)", ["f_up", "f_down"]),
    "b": ("option (b): gen SR (f) and gen sideband (f_{SB})", ["f_up", "f_down", "fSB_up", "fSB_down"]),
}


# =================================================================================================================== #
#                                                    Input                                                            #
# =================================================================================================================== #
def load(args, lep, tag):
    """the signal templates of one channel and fit region, or None if the input does not exist"""
    path = summary_path(args.input_dir, args.region, args.year, lep, tag)
    if not os.path.exists(path):
        print("  %s %s: no Combine input summary %s (run buildCombineInput.py --tag %s)" % (lep, tag, path, tag))
        return None
    with open(path) as f:
        summary = json.load(f)
    rf = ROOT.TFile.Open(summary["root_file"])
    out = {}
    for key, (name, _, _, _) in TEMPLATES.items():
        if name is None:
            continue
        h = rf.Get(name)
        if not h:
            print("  %s: %s missing in %s (identical to nominal and not written?)" % (summary["bin"], name, summary["root_file"]))
            continue
        out[key] = h.Clone("%s_%s" % (key, summary["bin"]))
        out[key].SetDirectory(0)
    rf.Close()
    if "nominal" not in out:
        raise RuntimeError("no %s template in %s" % (SIGNAL, summary["root_file"]))
    return {"summary": summary, "hists": out}


def add_channels(loaded, tag):
    """sum of the templates of several channels (bin by bin, stat. errors in quadrature)"""
    hists = {}
    for entry in loaded:
        for key, h in entry["hists"].items():
            if key not in hists:
                hists[key] = h.Clone("%s_combined_%s" % (key, tag))
                hists[key].SetDirectory(0)
            else:
                if not pu.same_axis(hists[key], h):
                    raise RuntimeError("%s: different binning in the channels" % key)
                hists[key].Add(h)
    keys = set.intersection(*[set(e["hists"]) for e in loaded])
    return {k: h for k, h in hists.items() if k in keys}


def add_sums(hists):
    """both parameters moved together: nominal + (f template - nominal) + (f_SB template - nominal)"""
    for d in ("up", "down"):
        if "f_" + d in hists and "fSB_" + d in hists:
            h = hists["f_" + d].Clone("sum_%s_%s" % (d, hists["nominal"].GetName()))
            h.SetDirectory(0)
            h.Add(hists["fSB_" + d])
            h.Add(hists["nominal"], -1.)
            hists["sum_" + d] = h


# =================================================================================================================== #
#                                                 Asymmetry and D~                                                    #
# =================================================================================================================== #
def asymmetry(h, nominal):
    """
    2-bin asymmetry A and D~ = 5 A, with the MC stat. uncertainty of the nominal template (bins of the nominal
    errors, same events). The observable binning must have a bin edge at 0.
    """
    ax = h.GetXaxis()
    i0 = ax.FindBin(0.)
    if abs(ax.GetBinLowEdge(i0)) > 1e-9:
        raise RuntimeError("%s: no bin edge at 0, the 2-bin asymmetry is not defined" % h.GetName())
    nb = h.GetNbinsX()
    neg, pos = h.Integral(1, i0 - 1), h.Integral(i0, nb)
    var_neg = sum(nominal.GetBinError(b) ** 2 for b in range(1, i0))
    var_pos = sum(nominal.GetBinError(b) ** 2 for b in range(i0, nb + 1))
    tot = pos + neg
    if tot <= 0:
        return float("nan"), float("nan"), float("nan")
    a = (pos - neg) / tot
    err = math.sqrt((2 * neg / tot ** 2) ** 2 * var_pos + (2 * pos / tot ** 2) ** 2 * var_neg)
    return a, D_FROM_A * a, D_FROM_A * err


# =================================================================================================================== #
#                                                     Drawing                                                         #
# =================================================================================================================== #
def draw(canvas, hists, keys, text, year, name):
    """nominal (black, with stat. errors) and the given variations, with variation / nominal below; D~ in the legend"""
    nominal = hists["nominal"]
    shown = [k for k in keys if k in hists]
    keep = []
    up, lo = pu.make_pads(canvas, 0, 1, name=name)
    keep += [up, lo]

    # ---- upper pad
    up.cd()
    n_leg = 2 + len(shown)          # nominal, MC stat. band, variations
    ncol = 1 if n_leg <= 4 else 2
    rows = int(math.ceil(n_leg / float(ncol)))
    step = 1.35 * (pu.TEXT_PX - 6) / pu.pad_px(up)
    t, b = up.GetTopMargin(), up.GetBottomMargin()
    text_top = pu.text_start_below_logo(up)
    text_bottom = text_top - 1.35 * pu.TEXT_PX / pu.pad_px(up) * len(text)
    leg_top = text_bottom - 0.01
    leg_bottom = leg_top - rows * step
    frac = max((leg_bottom - 0.02 - b) / (1 - t - b), 0.3)

    frame = nominal.Clone("frame_" + name)
    frame.Reset()
    keep.append(frame)
    top = max(hists[k].GetMaximum() for k in ["nominal"] + shown)
    frame.SetMinimum(0)
    frame.SetMaximum(top / frac)
    pu.style_axes(frame, pu.pad_px(up), X_TITLE, pu.y_title(nominal, ""), show_x=False)
    frame.Draw("axis")

    dtilde = {k: asymmetry(hists[k], nominal) for k in ["nominal"] + shown}
    styled = {}
    for k in ["nominal"] + shown:
        _, _, colour, lstyle = TEMPLATES[k]
        h = hists[k].Clone("%s_%s_draw" % (k, name))
        h.SetDirectory(0)
        c = ROOT.TColor.GetColor(colour)
        h.SetLineColor(c)
        h.SetMarkerColor(c)
        h.SetMarkerSize(0)
        h.SetLineWidth(3 if k == "nominal" else 2)
        h.SetLineStyle(lstyle)
        h.SetFillStyle(0)
        styled[k] = h
        keep.append(h)
    for k in shown:
        styled[k].Draw("hist same")
    styled["nominal"].Draw("hist same")
    nom_err = styled["nominal"].Clone("nom_err_" + name)
    nom_err.Draw("e1 same")
    keep.append(nom_err)
    up.RedrawAxis()

    x0 = up.GetLeftMargin() + CMS_lumi.relPosX * (1 - up.GetLeftMargin() - up.GetRightMargin())
    leg = ROOT.TLegend(x0 - 0.01, leg_bottom, 1 - up.GetRightMargin() - 0.02, leg_top)
    leg.SetNColumns(ncol)
    leg.SetTextFont(43)
    leg.SetTextSize(pu.TEXT_PX - 6)
    leg.SetFillStyle(0)
    stat_band = pu.band_graph(nominal, pu.stat_errors(nominal), pu.stat_errors(nominal), relative=True)
    stat_band.SetFillColor(pu.COL_STAT)
    stat_band.SetFillStyle(1001)
    stat_band.SetLineWidth(0)
    keep.append(stat_band)
    _, d, e = dtilde["nominal"]
    leg.AddEntry(styled["nominal"], "Nominal  #tilde{D} = %+.3f #pm %.3f" % (d, e), "l")
    leg.AddEntry(stat_band, "MC stat. unc. (nominal)", "f")
    for k in shown:
        leg.AddEntry(styled[k], "%s  #tilde{D} = %+.3f" % (TEMPLATES[k][1], dtilde[k][1]), "l")
    leg.Draw()
    keep.append(leg)
    pu.cms_label(up, year, with_data=False)
    keep.append(pu.text_lines(up, text, x0, text_top))

    # ---- ratio pad
    lo.cd()
    rframe = nominal.Clone("rframe_" + name)
    rframe.Reset()
    keep.append(rframe)
    ratios = []
    for k in shown:
        r = styled[k].Clone(styled[k].GetName() + "_ratio")
        r.SetDirectory(0)
        for i in range(1, r.GetNbinsX() + 2):
            n = nominal.GetBinContent(i)
            r.SetBinContent(i, hists[k].GetBinContent(i) / n if n else 1.)
            r.SetBinError(i, 0.)
        ratios.append(r)
    dev = max([abs(r.GetBinContent(i) - 1) for r in ratios for i in range(1, r.GetNbinsX() + 1)] +
              [nominal.GetBinError(i) / nominal.GetBinContent(i) for i in range(1, nominal.GetNbinsX() + 1) if nominal.GetBinContent(i) > 0])
    d = min(max(1.3 * dev, 0.005), 0.9)
    rframe.SetMinimum(1 - d)
    rframe.SetMaximum(1 + d)
    pu.style_axes(rframe, pu.pad_px(lo), X_TITLE, "Var. / nom.")
    rframe.GetYaxis().SetNdivisions(505)
    rframe.Draw("axis")
    stat_band.Draw("2 same")
    line = ROOT.TLine(nominal.GetXaxis().GetXmin(), 1, nominal.GetXaxis().GetXmax(), 1)
    line.SetLineStyle(2)
    line.Draw()
    keep.append(line)
    for r in ratios:
        r.Draw("hist same")
    keep += ratios
    lo.RedrawAxis()
    return keep, dtilde


# =================================================================================================================== #
#                                                       Main                                                          #
# =================================================================================================================== #
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--channel", nargs="*", default=cfg.CHANNELS, choices=cfg.CHANNELS)
    parser.add_argument("--tag", nargs="*", default=["SR", "SB"], choices=sorted(combine.FIT_REGIONS))
    parser.add_argument("--option", nargs="*", default=["a", "b"], choices=sorted(OPTIONS))
    parser.add_argument("--year", default=combine.YEAR, choices=sorted(cfg.LUMI_PERIOD))
    parser.add_argument("--region", default="Merged", help="region of the Combine input (buildCombineInput.py --region)")
    parser.add_argument("--input-dir", default=combine.OUTPUT_DIR,
                        help="directory of the Combine inputs and their JSON summaries ({lep} is replaced)")
    parser.add_argument("--outdir", default=None, help="default: plotConfig.OUTPUT_DIR/NoSCTemplates/<channel>")
    parser.add_argument("--combine-channels", action="store_true",
                        help="sum the selected channels (default both: the full era) instead of one plot per channel")
    parser.add_argument("--show-sum", action="store_true", help="option (b): also draw both parameters moved together")
    parser.add_argument("--book-only", action="store_true", help="only write the multi-page pdf")
    args = parser.parse_args()

    pu.setup_style()
    views = [("combined", args.channel)] if args.combine_channels else [(lep, [lep]) for lep in args.channel]
    for view, leps in views:
        outdir = (args.outdir.format(lep=view) if args.outdir else
                  os.path.join(cfg.OUTPUT_DIR.format(year=args.year), "NoSCTemplates", view))
        out = pu.Output(outdir, "NoSCTemplates_%s_%s.pdf" % (args.year, view), individual=not args.book_only)
        csv = ["region,option,template,A,Dtilde,Dtilde_stat,Dtilde_minus_nominal"]
        for tag in args.tag:
            loaded = [load(args, lep, tag) for lep in leps]
            if any(e is None for e in loaded):
                continue
            hists = loaded[0]["hists"] if len(loaded) == 1 else add_channels(loaded, tag)
            add_sums(hists)
            bin_label = loaded[0]["summary"]["bin"] if len(loaded) == 1 else "%s_combined_%s" % (args.year, tag)
            channel_label = (cfg.CHANNEL_LABEL[leps[0]] if len(leps) == 1 else
                             "e/#mu+jets" if sorted(leps) == ["electron", "muon"] else " + ".join(cfg.CHANNEL_LABEL[l] for l in leps))
            print("\n%s %s, %s, signal (%s) templates of the Combine input" % (args.year, view, bin_label, SIGNAL))
            print("  %-34s %10s %18s %16s" % ("template", "A", "D~ (= 5 A)", "D~ - nominal"))
            for opt in args.option:
                title, keys = OPTIONS[opt]
                if opt == "b" and args.show_sum:
                    keys = keys + ["sum_up", "sum_down"]
                text = ["%s, %s" % (channel_label, REGION_TEXT.get(tag, tag)), "t#bar{t} (#font[12]{l}+jets), " + title]
                name = "NoSCTemplates_%s_option%s" % (bin_label, opt)
                c = ROOT.TCanvas("c_" + name, "", 800, 800)
                keep, dtilde = draw(c, hists, keys, text, args.year, name)
                out.save(c, name, keep=(c, keep))
                print("  option (%s)" % opt)
                d_nom = dtilde["nominal"][1]
                for k, (a, d, e) in dtilde.items():
                    label = TEMPLATES[k][1].replace("#minus", "-").replace("_{SB}", "_SB") + ("  (%s)" % TEMPLATES[k][0] if TEMPLATES[k][0] else "  (sum)")
                    print("    %-32s %+10.4f %+10.4f +- %.4f %+16.4f" % (label, a, d, e, d - d_nom))
                    csv.append("%s,%s,%s,%g,%g,%g,%g" % (tag, opt, k, a, d, e, d - d_nom))
        os.makedirs(outdir, exist_ok=True)
        with open(os.path.join(outdir, "Dtilde_%s_%s.csv" % (args.year, view)), "w") as f:
            f.write("\n".join(csv) + "\n")
        out.close()


if __name__ == "__main__":
    main()
