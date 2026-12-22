"""
makeMigrationFromTree.py -- build the migration histograms of ZprimeSemiLeptonicMigrationHists from the AnalysisTree,
for topology categories that the current Analysis outputs do not have as histograms yet (the resolved categories).
This lets scanSidebandRegionsResolved.py choose the sideband boundaries BEFORE the rerun that fills
Migration_Resolved_Chi2lt<max>_Njet<min>plus in the Analysis module itself.

What it reproduces (ZprimeSemiLeptonicMigrationHists::fill, same binning):
    gen_M_tt, gen_cosThetaStar            all gen l+jets events of the category        (efficiency numerators)
    M_tt_gen_vs_reco, cosThetaStar_gen_vs_reco   the same events with a reconstructed ttbar system (reco M_tt >= 0,
                                                 |reco cos theta*| <= 1)                (migration matrices)
Branches used (TTToSemiLeptonic AnalysisTree):
    gen_semilep, gen_M_tt, gen_cosThetaStar     gen truth (EntanglementGenOutput)
    M_tt, cos_PosTop_beam                       reco m_tt and cos theta* of the best candidate (SpinCorrelations)
    is_toptag_reconstruction, chi2              topology and chi2 of the best candidate
    N_Ak4                                       number of AK4 jets = event.jets->size() (same count as NJetSelection)
    eventweight                                 event weight (set in SpinCorrelations)
Categories (the same definitions as ZprimeAnalysisModule.cxx):
    Merged                                      is_toptag_reconstruction (the Analysis already requires chi2 < 30)
    Resolved_Chi2lt<max>_Njet<min>plus          !is_toptag_reconstruction && chi2 < max && N_Ak4 >= min

Check: Migration_Merged also exists as real histograms in the Analysis outputs; the script compares the two and
prints the relative differences (they should agree up to the event weight: eventweight is set in SpinCorrelations,
the histograms use event.weight at the time they are filled).

Usage:
    python3 makeMigrationFromTree.py --analysis-dir "/data/dust/.../{lep}/workdir_Analysis_UL18_{lep}/" --output migration_fromTree_UL18.root
    python3 scanSidebandRegionsResolved.py StrengthMaps_UL18.root --migration-file migration_fromTree_UL18.root \
        --topologies Merged Resolved_Chi2lt30_Njet4plus --sigma-f 0.189
"""
import argparse
import glob
import os

import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)

# binning of ZprimeSemiLeptonicMigrationHists.cxx (must stay identical: the scan checks it against the strength map)
N_MTT_BINS, MTT_MIN, MTT_MAX = 68, 300., 2000.
N_COS_BINS, COS_MIN, COS_MAX = 40, -1., 1.


def category_cuts(chi2_maxima, min_njets_list):
    """name -> selection string, in the order the Analysis module defines them"""
    cuts = {"Merged": "is_toptag_reconstruction"}
    for chi2_max in chi2_maxima:
        for min_njets in min_njets_list:
            name = "Resolved_Chi2lt%d_Njet%dplus" % (int(chi2_max), min_njets)
            cuts[name] = "!is_toptag_reconstruction && chi2 < %.6f && N_Ak4 >= %d" % (chi2_max, min_njets)
    return cuts


def input_files(args):
    files = []
    for lepton in args.channels:
        directory = args.analysis_dir.format(lep=lepton)
        found = sorted(glob.glob(os.path.join(directory, "uhh2.AnalysisModuleRunner.MC.TTToSemiLeptonic_%s_[0-9]*.root" % args.year)))
        if not found:
            raise SystemExit("no TTToSemiLeptonic outputs in %s" % directory)
        files += found
    return files


def check_branches(path, tree_name):
    needed = ["gen_semilep", "gen_M_tt", "gen_cosThetaStar", "M_tt", "cos_PosTop_beam", "is_toptag_reconstruction",
              "chi2", "N_Ak4", "eventweight"]
    root_file = ROOT.TFile.Open(path)
    tree = root_file.Get(tree_name)
    if not tree:
        raise SystemExit("no tree %s in %s" % (tree_name, path))
    missing = [b for b in needed if not tree.GetBranch(b)]
    root_file.Close()
    if missing:
        raise SystemExit("branches missing in %s: %s" % (path, ", ".join(missing)))


def book_category(frame):
    """lazy histograms of one category, filled exactly like ZprimeSemiLeptonicMigrationHists::fill"""
    reconstructed = frame.Filter("M_tt >= 0. && fabs(cos_PosTop_beam) <= 1.")
    return {
        "gen_M_tt": frame.Histo1D(("gen_M_tt", "gen m_{t#bar{t}} [GeV]", N_MTT_BINS, MTT_MIN, MTT_MAX), "gen_M_tt", "w"),
        "gen_cosThetaStar": frame.Histo1D(("gen_cosThetaStar", "gen cos#theta*", N_COS_BINS, COS_MIN, COS_MAX), "gen_cosThetaStar", "w"),
        "M_tt_gen_vs_reco": reconstructed.Histo2D(("M_tt_gen_vs_reco", "x=gen m_{t#bar{t}} [GeV], y=reco m_{t#bar{t}} [GeV]",
                                                   N_MTT_BINS, MTT_MIN, MTT_MAX, N_MTT_BINS, MTT_MIN, MTT_MAX), "gen_M_tt", "M_tt", "w"),
        "cosThetaStar_gen_vs_reco": reconstructed.Histo2D(("cosThetaStar_gen_vs_reco", "x=gen cos#theta*, y=reco cos#theta*",
                                                           N_COS_BINS, COS_MIN, COS_MAX, N_COS_BINS, COS_MIN, COS_MAX),
                                                          "gen_cosThetaStar", "cos_PosTop_beam", "w"),
    }


def compare_with_histograms(files, from_tree, folder="Migration_Merged"):
    """relative differences between the tree-made and the real Migration_Merged histograms"""
    summed = {}
    for path in files:
        root_file = ROOT.TFile.Open(path)
        for name in from_tree:
            h = root_file.Get("%s/%s" % (folder, name))
            if not h:
                root_file.Close()
                print("  (no %s/%s in %s: comparison skipped)" % (folder, name, os.path.basename(path)))
                return
            if name in summed:
                summed[name].Add(h)
            else:
                summed[name] = h.Clone("real_" + name)
                summed[name].SetDirectory(0)
        root_file.Close()
    print("check against the real %s histograms (integral incl. under/overflow, largest bin difference / bin):" % folder)
    for name, h_tree in from_tree.items():
        h_real = summed[name]
        i_tree = h_tree.Integral(0, -1) if h_tree.GetDimension() == 1 else h_tree.Integral(0, -1, 0, -1)
        i_real = h_real.Integral(0, -1) if h_real.GetDimension() == 1 else h_real.Integral(0, -1, 0, -1)
        worst = 0.
        for b in range(h_real.GetNcells()):
            v = h_real.GetBinContent(b)
            if v > 1e-3 * h_real.GetMaximum():
                worst = max(worst, abs(h_tree.GetBinContent(b) / v - 1.))
        print("  %-26s integral tree / histograms = %.4f, largest relative bin difference %.3f" % (name, i_tree / i_real if i_real else float("nan"), worst))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--analysis-dir", required=True, help="Analysis output directory, {lep} is replaced by the channel")
    parser.add_argument("--channels", nargs="+", default=["muon", "electron"])
    parser.add_argument("--year", default="UL18")
    parser.add_argument("--tree", default="AnalysisTree")
    parser.add_argument("--chi2-max", type=float, nargs="+", default=[30., 16., 9.])
    parser.add_argument("--min-njets", type=int, nargs="+", default=[2, 3, 4, 5])
    parser.add_argument("--threads", type=int, default=0, help="RDataFrame threads (0: off)")
    parser.add_argument("--output", default="migration_fromTree.root")
    args = parser.parse_args()

    if args.threads > 0:
        ROOT.EnableImplicitMT(args.threads)
    files = input_files(args)
    check_branches(files[0], args.tree)
    print("%d TTToSemiLeptonic files (%s)" % (len(files), ", ".join(args.channels)))

    file_list = ROOT.std.vector("string")()
    for path in files:
        file_list.push_back(path)
    # gen l+jets events only, like the histograms; "w" is the event weight
    base = ROOT.RDataFrame(args.tree, file_list).Filter("gen_semilep == 1", "gen l+jets").Define("w", "(double)eventweight")

    cuts = category_cuts(args.chi2_max, args.min_njets)
    booked = {name: book_category(base.Filter(cut, name)) for name, cut in cuts.items()}   # one pass over the trees

    output = ROOT.TFile(args.output, "RECREATE")
    for name, histograms in booked.items():
        directory = output.mkdir("Migration_" + name)
        directory.cd()
        for h in histograms.values():
            h.GetValue().Write()
        n_gen = histograms["gen_M_tt"].GetValue().Integral(0, -1)
        n_reco = histograms["M_tt_gen_vs_reco"].GetValue().Integral(0, -1, 0, -1)
        print("  Migration_%-30s weighted gen l+jets events %10.1f, with a reconstructed ttbar %10.1f" % (name, n_gen, n_reco))
    output.Close()
    print("written: %s" % args.output)

    compare_with_histograms(files, {k: v.GetValue() for k, v in booked["Merged"].items()})


if __name__ == "__main__":
    main()
