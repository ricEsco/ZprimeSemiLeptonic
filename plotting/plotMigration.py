"""
Gen <-> reco migration of the boosted-central signal region (SR: m_tt > 800 GeV and |cos theta*| < 0.4), its sideband
(m_tt > SidebandMttMin and |cos theta*| < SidebandCosThetaMax, outside the SR) and the rest, Merged region.

Input: the folders of ZprimeSemiLeptonicMigrationHists in the Analysis output of TTToSemiLeptonic (gen l+jets events)
    Migration_Gen     gen counts before any selection (efficiency denominator)
    Migration_Merged  gen counts in Merged + M_tt_gen_vs_reco, cosThetaStar_gen_vs_reco, Region_gen_vs_reco
Plots (per channel):
    M_tt / cosThetaStar gen (x) vs reco (y): weighted events, and normalised per gen column = P(reco bin | gen bin),
        SR edges as dashed, sideband edges as dotted lines
    Region_gen_vs_reco: 3 x 3 yields gen x reco (Outside, Sideband, SR), as events, normalised per reco row
        (composition of each reco region) and per gen column (where each gen region ends up)
    efficiency vs gen m_tt and gen cos theta*: Migration_Merged / Migration_Gen (gen l+jets, all gen values)
and prints the SR numbers:
    the 3 x 3 table and, per reco region, the fraction of events from each gen region (purity = gen SR fraction of reco SR)
    stability    = N(gen SR, reco SR) / N(gen SR)        within Merged
    efficiency   = N(gen SR) in Merged / N(gen SR) before selection

Usage:
    python3 plotMigration.py                     # UL18, both channels
    python3 plotMigration.py --rebin-mtt 4       # 100 GeV bins in the m_tt maps
"""
import argparse
import os

import ROOT

import CMS_lumi
import plotConfig as cfg
import plotUtils as pu

SAMPLE = "TTToSemiLeptonic"
GEN, RECO = "Migration_Gen", "Migration_Merged"
REGIONS = ["Outside", "Sideband", "SR"]
MAPS = [  # (name, axis title, rebin option)
    ("M_tt_gen_vs_reco",         "m_{t#bar{t}} [GeV]", "rebin_mtt"),
    ("cosThetaStar_gen_vs_reco", "cos#theta*",        "rebin_cos"),
]
EFFS = [("gen_M_tt", "gen m_{t#bar{t}} [GeV]", "rebin_mtt"), ("gen_cosThetaStar", "gen cos#theta*", "rebin_cos")]


def column_normalised(h):
    """each gen (x) column divided by its total (under/overflow in y included): P(reco | gen)"""
    out = h.Clone(h.GetName() + "_norm")
    for i in range(0, h.GetNbinsX() + 2):
        tot = sum(h.GetBinContent(i, j) for j in range(0, h.GetNbinsY() + 2))
        for j in range(0, h.GetNbinsY() + 2):
            out.SetBinContent(i, j, h.GetBinContent(i, j) / tot if tot > 0 else 0.)
            out.SetBinError(i, j, 0.)
    return out


def canvas_2d(name):
    c = ROOT.TCanvas(name, "", 900, 800)
    c.SetLeftMargin(0.14)
    c.SetRightMargin(0.20)
    c.SetTopMargin(0.08)
    c.SetBottomMargin(0.13)
    return c


def header(c):
    """'CMS <extra text>' above the frame (the 3 x 3 tables fill the whole frame; the luminosity goes in the text below)"""
    lat = ROOT.TLatex()
    lat.SetNDC()
    lat.SetTextFont(43)
    lat.SetTextSize(30)
    lat.SetTextAlign(11)
    lat.DrawLatex(c.GetLeftMargin(), 1. - c.GetTopMargin() + 0.015, "#bf{CMS} #it{%s}" % cfg.EXTRA_TEXT_SIM)
    return lat


def lumi_text(year):
    period = {16: CMS_lumi.lumi_2016, 17: CMS_lumi.lumi_2017, 18: CMS_lumi.lumi_2018, 2: CMS_lumi.lumi_Run2}
    return "%s (13 TeV)" % period[cfg.LUMI_PERIOD[year]]


def region_edges(h):
    """(SR m_tt min, SR |cos| max, sideband m_tt min, sideband |cos| max) from region_definition (ratios: job count cancels)"""
    sr_mtt, sr_cos = h.GetBinContent(1), h.GetBinContent(2)
    if sr_mtt <= 0 or sr_cos <= 0:
        return 800., 0.4, 600., 0.6
    return 800., 0.4, 800. * h.GetBinContent(3) / sr_mtt, 0.4 * h.GetBinContent(4) / sr_cos


def guide_lines(h, cuts, style=2):
    """region boundaries as lines in x and y (style 2: dashed, 3: dotted)"""
    lines = []
    x0, x1 = h.GetXaxis().GetXmin(), h.GetXaxis().GetXmax()
    y0, y1 = h.GetYaxis().GetXmin(), h.GetYaxis().GetXmax()
    for v in cuts:
        if not (x0 < v < x1):
            continue
        for l in (ROOT.TLine(v, y0, v, y1), ROOT.TLine(x0, v, x1, v)):
            l.SetLineStyle(style)
            l.SetLineWidth(2)
            l.SetLineColor(ROOT.kGray + 2)
            l.Draw()
            lines.append(l)
    return lines


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--channel", nargs="*", default=cfg.CHANNELS, choices=cfg.CHANNELS)
    parser.add_argument("--year", default="UL18", choices=sorted(cfg.LUMI_PERIOD))
    parser.add_argument("--rebin-mtt", type=int, default=1, help="merge m_tt bins (booked: 25 GeV, 300-2000 GeV)")
    parser.add_argument("--rebin-cos", type=int, default=1, help="merge cos theta* bins (booked: 0.05)")
    parser.add_argument("--input-dir", default=None, help="default: plotConfig.ANALYSIS_DIR ({lep} is replaced)")
    parser.add_argument("--outdir", default=None, help="default: plotConfig.OUTPUT_DIR/Migration/<channel>")
    parser.add_argument("--book-only", action="store_true", help="only write the multi-page pdf")
    parser.add_argument("--rebuild", action="store_true", help="re-read the job outputs instead of the cache")
    args = parser.parse_args()

    pu.setup_style()
    ROOT.gStyle.SetPalette(ROOT.kBird)
    ROOT.gStyle.SetPaintTextFormat(".1f")
    paths = (["%s/%s" % (RECO, m[0]) for m in MAPS] + ["%s/Region_gen_vs_reco" % RECO, "%s/region_definition" % RECO]
             + ["%s/%s" % (f, e[0]) for f in (GEN, RECO) for e in EFFS]
             + ["%s/gen_region" % f for f in (GEN, RECO)] + ["%s/gen_category" % f for f in (GEN, RECO)])

    for lep in args.channel:
        indir = (args.input_dir or cfg.ANALYSIS_DIR).format(year=args.year, lep=lep)
        outdir = (args.outdir.format(lep=lep) if args.outdir else
                  os.path.join(cfg.OUTPUT_DIR.format(year=args.year), "Migration", lep))
        hists = pu.cached(os.path.join(outdir, "cache_migration.root"),
                          [(indir, args.year, {"sig": [SAMPLE]}, "MC", paths)], args.rebuild)["sig"]
        missing = [p for p in paths if p not in hists]
        if missing:
            print("  %s: missing %s (re-run the Analysis with ZprimeSemiLeptonicMigrationHists)" % (lep, ", ".join(missing)))
            continue
        out = pu.Output(outdir, "Migration_%s_%s.pdf" % (args.year, lep), individual=not args.book_only)
        label = "%s, Merged, gen l+jets" % cfg.CHANNEL_LABEL[lep]
        keep = []
        sr_mtt, sr_cos, sb_mtt, sb_cos = region_edges(hists["%s/region_definition" % RECO])
        edges = {"M_tt_gen_vs_reco": ([sr_mtt], [sb_mtt]), "cosThetaStar_gen_vs_reco": ([-sr_cos, sr_cos], [-sb_cos, sb_cos])}
        sb_text = "SB: m_{t#bar{t}} > %g GeV, |cos#theta*| < %g" % (sb_mtt, sb_cos)

        # ------------------------------------------------ 2D migration maps ------------------------------------------------ #
        for name, title, rebin_opt in MAPS:
            h = hists["%s/%s" % (RECO, name)].Clone(name + "_" + lep)
            n = getattr(args, rebin_opt)
            if n > 1:
                h.Rebin2D(n, n)
            for norm in (False, True):
                hh = column_normalised(h) if norm else h
                c = canvas_2d("c_%s_%s_%d" % (name, lep, norm))
                hh.GetXaxis().SetTitle("gen " + title)
                hh.GetYaxis().SetTitle("reco " + title)
                hh.GetZaxis().SetTitle("P(reco | gen)" if norm else "Events")
                hh.GetZaxis().SetTitleOffset(1.6)
                if norm:
                    hh.SetMinimum(0.)
                    hh.SetMaximum(1.)
                hh.Draw("COLZ")
                keep += [hh, guide_lines(hh, edges[name][0], 2), guide_lines(hh, edges[name][1], 3)]
                pu.cms_label(c, args.year, False, lumi=not norm)
                keep.append(pu.text_lines(c, [label], 0.16, pu.text_start_below_logo(c), align=13))
                out.save(c, name + ("_colnorm" if norm else ""), keep=(c, hh))

        # ------------------------------------------------ regions 3 x 3 ------------------------------------------------ #
        reg = hists["%s/Region_gen_vs_reco" % RECO].Clone("Region_" + lep)
        n = [[reg.GetBinContent(g + 1, r + 1) for r in range(3)] for g in range(3)]   # n[gen][reco]
        reco_tot = [sum(n[g][r] for g in range(3)) for r in range(3)]
        gen_tot = [sum(n[g][r] for r in range(3)) for g in range(3)]
        frac = lambda a, b: a / b if b > 0 else float("nan")
        purity, stability = frac(n[2][2], reco_tot[2]), frac(n[2][2], gen_tot[2])
        gen_sr_all = hists["%s/gen_region" % GEN].GetBinContent(3)
        gen_sr_merged = hists["%s/gen_region" % RECO].GetBinContent(3)
        eff = frac(gen_sr_merged, gen_sr_all)

        row_norm, col_norm = reg.Clone("Region_rownorm_" + lep), reg.Clone("Region_colnorm_" + lep)
        for g in range(3):
            for r in range(3):
                row_norm.SetBinContent(g + 1, r + 1, frac(n[g][r], reco_tot[r]) if reco_tot[r] > 0 else 0.)
                col_norm.SetBinContent(g + 1, r + 1, frac(n[g][r], gen_tot[g]) if gen_tot[g] > 0 else 0.)
        for h, tag, ztitle, fmt in ((reg, "", "Events", ".1f"),
                                    (row_norm, "_recoComposition", "fraction of the reco region", ".3f"),
                                    (col_norm, "_genFate", "fraction of the gen region", ".3f")):
            ROOT.gStyle.SetPaintTextFormat(fmt)
            c = canvas_2d("c_Region%s_%s" % (tag, lep))
            c.SetCanvasSize(900, 950)
            c.SetBottomMargin(0.27)
            c.SetLeftMargin(0.19)
            h.GetXaxis().SetLabelSize(0.04)
            h.GetYaxis().SetLabelSize(0.04)
            h.SetMarkerSize(1.8)
            h.GetZaxis().SetTitle(ztitle)
            h.GetZaxis().SetTitleOffset(1.6)
            if tag:
                h.SetMinimum(0.)
                h.SetMaximum(1.)
            h.Draw("COLZ TEXT")
            c.SetTopMargin(0.09)
            keep.append(header(c))
            first = label + ("" if tag else ",  " + lumi_text(args.year))
            keep.append(pu.text_lines(c, [first, "SR: m_{t#bar{t}} > 800 GeV, |cos#theta*| < 0.4;  " + sb_text,
                                          "purity %.3f,  stability %.3f,  efficiency %.3g" % (purity, stability, eff)],
                                      0.12, 0.15))
            c.Modified()
            c.Update()
            out.save(c, "Region_gen_vs_reco" + tag, keep=(c, h))
        ROOT.gStyle.SetPaintTextFormat(".1f")

        print("\n%s %s, gen l+jets TTToSemiLeptonic in Merged; SR: m_tt > 800 GeV, |cos theta*| < 0.4; sideband: m_tt > %g GeV, |cos theta*| < %g"
              % (args.year, lep, sb_mtt, sb_cos))
        print("  %-16s" % "" + "".join("%14s" % ("gen " + g) for g in REGIONS) + "%14s" % "total")
        for r in reversed(range(3)):
            print("  %-16s" % ("reco " + REGIONS[r]) + "".join("%14.1f" % n[g][r] for g in range(3)) + "%14.1f" % reco_tot[r])
        print("  composition of each reco region (fraction from gen Outside / Sideband / SR):")
        for r in reversed(range(3)):
            print("    reco %-9s %s" % (REGIONS[r], "  ".join("%.4f" % frac(n[g][r], reco_tot[r]) for g in range(3))))
        print("  purity (gen SR in reco SR) %.4f   stability %.4f   gen-SR efficiency %.4g (%.1f in Merged / %.1f before selection)"
              % (purity, stability, eff, gen_sr_merged, gen_sr_all))
        cat = hists["%s/gen_category" % RECO]
        tot = cat.GetBinContent(1) + cat.GetBinContent(2)
        if tot > 0:
            print("  not gen l+jets in Merged (TTToSemiLeptonic): %.4f of the events (not in the maps)" % (cat.GetBinContent(2) / tot))

        # ------------------------------------------------ efficiency vs gen ------------------------------------------------ #
        for name, title, rebin_opt in EFFS:
            num = hists["%s/%s" % (RECO, name)].Clone("num_%s_%s" % (name, lep))
            den = hists["%s/%s" % (GEN, name)].Clone("den_%s_%s" % (name, lep))
            n = getattr(args, rebin_opt)
            if n > 1:
                num.Rebin(n)
                den.Rebin(n)
            num.Divide(num, den, 1., 1., "B")
            c = ROOT.TCanvas("c_eff_%s_%s" % (name, lep), "", 800, 700)
            c.SetLeftMargin(0.15)
            c.SetTopMargin(0.08)
            c.SetBottomMargin(0.13)
            num.SetLineColor(ROOT.kBlack)
            num.SetMarkerStyle(20)
            num.GetXaxis().SetTitle(title)
            num.GetYaxis().SetTitle("Merged / before selection")
            num.SetMinimum(0.)
            num.SetMaximum(1.4 * max(num.GetMaximum(), 1e-6))
            num.Draw("E1")
            pu.cms_label(c, args.year, False, lumi=False)
            keep.append(pu.text_lines(c, [label], 0.18, pu.text_start_below_logo(c)))
            out.save(c, "efficiency_" + name, keep=(c, num))
        out.close()


if __name__ == "__main__":
    main()
