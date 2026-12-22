"""
scanSidebandRegionsResolved.py -- choose the SB1 boundary by minimising Q when the fit has several reco topologies
(Merged + one resolved category). Same method as scanSidebandRegions.py (Merged only); the derivation is in
docs/sidebandScan_Q.pdf, the section numbers in the comments ("doc sec. N") point there. What is different here:

  1. TOPOLOGIES. Every topology t (Merged, Resolved_Chi2lt<max>_Njet<min>plus, ...) has its own selection efficiency
     and migration, and its own two channels in the fit (reco SR_t, reco SB1_t). The NoSC parameters are gen-level
     and therefore SHARED by all topologies: one f and one f_SB1, hence ONE SB1 boundary for all topologies.
  2. RECTANGULAR SB1 only (what the Analysis config SidebandMttMin / SidebandCosThetaMax can express):
         SR  : m_tt > 800 GeV, |cos theta*| < 0.4
         SB1 : not SR, m_tt > m_lo, |cos theta*| < c          (floated, parameter f_SB1)
         SB2 : everything else                                 (fixed at SM)
  3. INPUTS of the migration: either the Analysis outputs (folders Migration_<topology>, after the rerun) or one file
     made by makeMigrationFromTree.py from the current AnalysisTree (before the rerun).

The figure of merit, per boundary (m_lo, c), in units of sigma(f):
    Q = sqrt(cost_stat^2 + cost_nonuniformity^2 + cost_SB2^2)
    cost_stat            floating f_SB1 widens sigma(f)                                         (doc sec. 4)
    cost_nonuniformity   the true NoSC fraction varies across SB1 with D~, slope set by f_ref   (doc sec. 5)
    cost_SB2             SB2 is fixed at 0 but the truth there is f_alt                         (doc sec. 6)
Adding the resolved events makes sigma(f) smaller, so give --sigma-f the EXPECTED sigma(f) of the combined fit
(Merged + resolved); f_ref and f_alt are in units of f and do not change. The assumption costs then weigh more.

Usage:
  # before the rerun: migration from the trees
  python3 makeMigrationFromTree.py --analysis-dir "/data/dust/.../{lep}/workdir_Analysis_UL18_{lep}/" --output migration_fromTree_UL18.root
  python3 scanSidebandRegionsResolved.py StrengthMaps_UL18.root --migration-file migration_fromTree_UL18.root \
      --topologies Merged Resolved_Chi2lt30_Njet4plus --sigma-f 0.15
  # after the rerun: migration from the Analysis outputs
  python3 scanSidebandRegionsResolved.py StrengthMaps_UL18.root --migration-dir "/data/dust/.../{lep}/workdir_Analysis_UL18_{lep}/" \
      --topologies Merged Resolved_Chi2lt30_Njet4plus --sigma-f 0.15
Output: best boundaries, Pareto front, reference boundaries, and a csv (read by plotSidebandScan.py).
"""
import argparse
import glob
import math
import os

import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)

# D-tilde = (kappa_l kappa_b)^-1 * alpha for cHel_P3n (lepton and b-quark spin analysers)
DTILDE_PER_ALPHA = 2.5

# Signal region, fixed by the analysis (EntanglementRegions.h)
SR_MTT_MIN = 800.
SR_ABS_COS_MAX = 0.4


# =================================================================================================================== #
#                                 Step 1: inputs on the gen grid (doc sec. 2)                                         #
# =================================================================================================================== #
# Conventions for the arrays below
#   gen grid:  [mtt_bin, cos_bin], mtt bins of the map + one overflow bin (m_tt > 2000 GeV), cos bins of the map
#   reco grid: [mtt_bin, cos_bin], with an underflow AND an overflow bin in m_tt (reco m_tt can fall below 300 GeV)

class StrengthMap:
    """Gen-level inclusive strength map: generated events and alpha per gen cell."""

    def __init__(self, path, folder, observable):
        root_file = ROOT.TFile.Open(path)
        profile = root_file.Get("%s/alpha_%s" % (folder, observable)) if root_file else None
        if not profile:
            raise SystemExit("no %s/alpha_%s in %s" % (folder, observable, path))
        self.n_mtt_bins = profile.GetNbinsX()
        self.n_cos_bins = profile.GetNbinsY()
        mtt_bins = range(1, self.n_mtt_bins + 2)          # + overflow
        cos_bins = range(1, self.n_cos_bins + 1)
        # GetBinEntries = sum of generator weights in the cell = number of generated events (up to a constant)
        self.generated_events = np.array([[profile.GetBinEntries(profile.GetBin(i, j)) for j in cos_bins] for i in mtt_bins])
        # bin content of the profile = generator-weighted mean of prefactor * sign(O) = alpha
        self.alpha = np.array([[profile.GetBinContent(profile.GetBin(i, j)) for j in cos_bins] for i in mtt_bins])

        mtt_axis, cos_axis = profile.GetXaxis(), profile.GetYaxis()
        self.mtt_min, self.mtt_max = mtt_axis.GetXmin(), mtt_axis.GetXmax()
        self.mtt_bin_width = (self.mtt_max - self.mtt_min) / self.n_mtt_bins
        # bin centres; the overflow bin gets a centre just above the axis so it is classified as high m_tt
        self.gen_mtt_centres = np.array([mtt_axis.GetBinCenter(i) for i in range(1, self.n_mtt_bins + 1)]
                                        + [self.mtt_max + 0.5 * self.mtt_bin_width])
        self.cos_centres = np.array([cos_axis.GetBinCenter(j) for j in cos_bins])
        # the reco grid has one more m_tt bin below the axis (underflow)
        self.reco_mtt_centres = np.concatenate([[self.mtt_min - 0.5 * self.mtt_bin_width], self.gen_mtt_centres])
        root_file.Close()

    @property
    def dtilde(self):
        return DTILDE_PER_ALPHA * self.alpha


MIGRATION_HISTOGRAMS = ["M_tt_gen_vs_reco", "cosThetaStar_gen_vs_reco", "gen_M_tt", "gen_cosThetaStar"]


def read_migration_histograms(settings, folder):
    """The four migration histograms of one topology, summed over the lepton channels, from either input."""
    if settings.migration_file:
        root_file = ROOT.TFile.Open(settings.migration_file)
        histograms = {}
        for name in MIGRATION_HISTOGRAMS:
            h = root_file.Get("%s/%s" % (folder, name)) if root_file else None
            if not h:
                raise SystemExit("%s/%s missing in %s" % (folder, name, settings.migration_file))
            histograms[name] = h.Clone("%s_%s" % (folder, name))
            histograms[name].SetDirectory(0)
        root_file.Close()
        return histograms, 1

    histograms, n_files = {}, 0
    for lepton in settings.channels:
        directory = settings.migration_dir.format(lep=lepton)
        files = sorted(glob.glob(os.path.join(directory, "uhh2.AnalysisModuleRunner.MC.TTToSemiLeptonic_%s_[0-9]*.root" % settings.year)))
        if not files:
            raise SystemExit("no TTToSemiLeptonic outputs in %s" % directory)
        for path in files:
            root_file = ROOT.TFile.Open(path)
            for name in MIGRATION_HISTOGRAMS:
                h = root_file.Get("%s/%s" % (folder, name))
                if not h:
                    raise SystemExit("%s/%s missing in %s (not filled before the rerun? use --migration-file)" % (folder, name, path))
                if name in histograms:
                    histograms[name].Add(h)
                else:
                    histograms[name] = h.Clone("%s_%s" % (folder, name))
                    histograms[name].SetDirectory(0)
            root_file.Close()
            n_files += 1
    return histograms, n_files


class Topology:
    """
    Selection efficiency and migration probabilities of one reco topology, and its expected selected events per gen
    cell. Unlike the Merged-only scan, the normalisation matters here: it sets how much each topology weighs in the
    fit. The expected events are therefore normalised to the topology's selected (weighted) yield.
    """

    def __init__(self, name, settings, strength_map):
        self.name = name
        folder = settings.folder_pattern.format(topo=name)
        histograms, self.n_files = read_migration_histograms(settings, folder)
        mtt_matrix, cos_matrix = histograms["M_tt_gen_vs_reco"], histograms["cosThetaStar_gen_vs_reco"]
        n_mtt, n_cos = strength_map.n_mtt_bins, strength_map.n_cos_bins
        if mtt_matrix.GetNbinsX() != n_mtt or cos_matrix.GetNbinsX() != n_cos:
            raise SystemExit("%s binning (%d x %d) differs from the strength map (%d x %d)"
                             % (folder, mtt_matrix.GetNbinsX(), cos_matrix.GetNbinsX(), n_mtt, n_cos))

        # P(reco m_tt bin | gen m_tt bin): rows = gen (bins + overflow), columns = reco (underflow + bins + overflow)
        gen_mtt_bins = list(range(1, n_mtt + 2))
        reco_mtt_bins = list(range(0, n_mtt + 2))
        counts = np.array([[mtt_matrix.GetBinContent(g, r) for r in reco_mtt_bins] for g in gen_mtt_bins])
        self.prob_reco_mtt_given_gen = counts / np.maximum(counts.sum(axis=1, keepdims=True), 1e-30)
        # P(reco cos bin | gen cos bin): cos theta* cannot leave [-1, 1]
        cos_bins = list(range(1, n_cos + 1))
        counts = np.array([[cos_matrix.GetBinContent(g, r) for r in cos_bins] for g in cos_bins])
        self.prob_reco_cos_given_gen = counts / np.maximum(counts.sum(axis=1, keepdims=True), 1e-30)

        # selection efficiency, factorised (assumption A1), times the generated events of the map
        selected_vs_mtt = np.array([histograms["gen_M_tt"].GetBinContent(i) for i in gen_mtt_bins])
        selected_vs_cos = np.array([histograms["gen_cosThetaStar"].GetBinContent(j) for j in cos_bins])
        generated = strength_map.generated_events
        generated_vs_mtt, generated_vs_cos = generated.sum(axis=1), generated.sum(axis=0)
        efficiency_vs_mtt = np.divide(selected_vs_mtt, generated_vs_mtt, out=np.zeros_like(generated_vs_mtt), where=generated_vs_mtt > 0)
        efficiency_vs_cos = np.divide(selected_vs_cos, generated_vs_cos, out=np.zeros_like(generated_vs_cos), where=generated_vs_cos > 0)
        selected = generated * efficiency_vs_mtt[:, None] * efficiency_vs_cos[None, :]
        # normalise to the selected yield of this topology, so the topologies weigh correctly against each other
        self.selected_yield = selected_vs_mtt.sum()
        self.selected_events = selected * (self.selected_yield / selected.sum()) if selected.sum() > 0 else selected

    def events_in_reco_regions(self, reco_masks):
        """
        events_in_reco[R][gen cell] = selected events of the gen cell x P(reco cell in R | gen cell)       (doc sec. 2)
        with P(reco cell | gen cell) = P(reco m_tt | gen m_tt) x P(reco cos | gen cos)                      (assumption A2)
        """
        events_in_reco = {}
        for region, mask in reco_masks.items():
            prob_in_region = self.prob_reco_mtt_given_gen @ mask.astype(float) @ self.prob_reco_cos_given_gen.T
            events_in_reco[region] = self.selected_events * prob_in_region
        return events_in_reco


# =================================================================================================================== #
#                                 Step 2: the regions for one boundary choice                                         #
# =================================================================================================================== #
class SidebandBoundary:
    """SB1 = not SR, m_tt > m_lo, |cos theta*| < c  (rectangular: SidebandMttMin = m_lo, SidebandCosThetaMax = c)."""

    def __init__(self, m_lo, c):
        self.m_lo, self.c = m_lo, c

    def masks(self, mtt_centres, cos_centres):
        """Boolean arrays [mtt_bin, cos_bin] for SR, SB1 and SB2 on the grid given by the bin centres."""
        mtt, abs_cos = np.meshgrid(mtt_centres, np.abs(cos_centres), indexing="ij")
        signal_region = (mtt > SR_MTT_MIN) & (abs_cos < SR_ABS_COS_MAX)
        sideband_1 = (mtt > self.m_lo) & (abs_cos < self.c) & ~signal_region
        sideband_2 = ~(signal_region | sideband_1)
        return {"SR": signal_region, "SB1": sideband_1, "SB2": sideband_2}


# =================================================================================================================== #
#                            Step 3: the linear model of the fit and its Fisher matrix                                #
# =================================================================================================================== #
# Model (doc sec. 3). In reco region R of topology t, the asymmetry of sign(O) of the selected ttbar events is
#     A_Rt = sum over gen cells b of  N_Rtb * alpha_b * (1 - f_g(b)) / (2 N_Rt),   N_Rt = sum_b N_Rtb
# with f_g(b) the NoSC parameter of the gen region of cell b (f for the gen SR, f_SB1 for SB1, 0 for the fixed SB2).
# The parameters do not depend on t: every topology sees the same f and f_SB1.
# Jacobian:  dA_Rt / df_g = - sum over b in gen region g of N_Rtb * alpha_b / (2 N_Rt)
# Each channel (R, t) is an independent counting measurement with variance ~ 1 / N_Rt (assumption A4), so
#     F = J^T diag(N_Rt) J ,   covariance of the fitted parameters = F^-1   (Cramer-Rao, exact for a linear model)

class Channel:
    """One channel of the fit: reco region R of topology t, with the expected events of every gen cell in it."""

    def __init__(self, topology_name, region, events_per_gen_cell):
        self.topology, self.region = topology_name, region
        self.events_per_gen_cell = events_per_gen_cell
        self.events = events_per_gen_cell.sum()

    def derivative(self, gen_mask, alpha):
        """dA/df_g for the gen region given by gen_mask"""
        return -(self.events_per_gen_cell * alpha)[gen_mask].sum() / (2. * self.events)

    def asymmetry_shift(self, gen_mask, alpha, true_f_per_cell):
        """change of the asymmetry if the gen cells in gen_mask had NoSC fraction true_f_per_cell instead of the model"""
        return -(self.events_per_gen_cell * alpha * true_f_per_cell)[gen_mask].sum() / (2. * self.events)


def fisher_covariance(channels, parameter_masks, alpha):
    """Jacobian, events per channel, and covariance = F^-1 (None if a parameter cannot be measured)."""
    jacobian = np.array([[channel.derivative(mask, alpha) for mask in parameter_masks] for channel in channels])
    events = np.array([channel.events for channel in channels])
    fisher = jacobian.T @ np.diag(events) @ jacobian
    try:
        covariance = np.linalg.inv(fisher)
    except np.linalg.LinAlgError:
        return jacobian, events, None
    if not np.all(np.isfinite(covariance)) or np.any(np.diag(covariance) <= 0):
        return jacobian, events, None
    return jacobian, events, covariance


def bias_on_parameters(covariance, jacobian, events, asymmetry_shift):
    """Linear error propagation (doc sec. 5): delta_theta = F^-1 J^T diag(N) delta_A."""
    return covariance @ jacobian.T @ (events * asymmetry_shift)


# =================================================================================================================== #
#                                Step 4: the three costs for one boundary (doc sec. 4-7)                              #
# =================================================================================================================== #
def evaluate_boundary(boundary, strength_map, topologies, settings):
    alpha, dtilde = strength_map.alpha, strength_map.dtilde
    gen_masks = boundary.masks(strength_map.gen_mtt_centres, strength_map.cos_centres)
    reco_masks = boundary.masks(strength_map.reco_mtt_centres, strength_map.cos_centres)
    events_in_reco = {t.name: t.events_in_reco_regions(reco_masks) for t in topologies}

    floated_sidebands = ["SB1", "SB2"] if settings.float_sb2 else ["SB1"]
    fixed_sidebands = [] if settings.float_sb2 else ["SB2"]
    floated_regions = ["SR"] + floated_sidebands                    # parameter 0 = f, then f_SB1 (, f_SB2)
    parameter_masks = [gen_masks[r] for r in floated_regions]
    # channels: every floated reco region in every topology
    channels = [Channel(t.name, region, events_in_reco[t.name][region]) for t in topologies for region in floated_regions]
    sr_channels = [c for c in channels if c.region == "SR"]

    result = {"boundary": boundary, "sidebands": {}}

    # ---- reference: the SR channels alone with every sideband fixed (doc sec. 4) ----
    jacobian_sr, events_sr, covariance_sr = fisher_covariance(sr_channels, [gen_masks["SR"]], alpha)
    sigma_ref = math.sqrt(covariance_sr[0, 0])

    # ---- the full model ----
    jacobian, events, covariance = fisher_covariance(channels, parameter_masks, alpha)
    if covariance is None:
        result.update(Q=float("inf"), cost_stat=float("inf"), cost_nonuniformity=0., cost_SB2=0., sigma_ratio=float("inf"))
        return result
    sigma_f = math.sqrt(covariance[0, 0])

    # ---- cost 1: statistics ----
    result["sigma_ratio"] = sigma_f / sigma_ref
    result["cost_stat"] = math.sqrt(max(result["sigma_ratio"] ** 2 - 1., 0.))

    # <D~> of the gen-SR events in the reco SR, n*alpha-weighted, all topologies together (sets the non-uniformity slope)
    weight_sr = sum((events_in_reco[t.name]["SR"] * alpha)[gen_masks["SR"]] for t in topologies)
    result["mean_dtilde_SR"] = (weight_sr * dtilde[gen_masks["SR"]]).sum() / weight_sr.sum()

    # ---- cost 2: non-uniformity inside each floated sideband (true f_b = f_X + slope * D~_b) ----
    slope = settings.f_ref / result["mean_dtilde_SR"]
    nonuniformity_costs = []
    for index, sideband in enumerate(floated_sidebands, start=1):
        in_sideband = gen_masks[sideband]
        shift = np.array([c.asymmetry_shift(in_sideband, alpha, slope * dtilde) for c in channels])
        cost = abs(bias_on_parameters(covariance, jacobian, events, shift)[0]) / settings.sigma_f
        nonuniformity_costs.append(cost)
        sigma_sideband = math.sqrt(covariance[index, index])
        # diagnostics (all topologies together, and per topology)
        weight_measuring = sum((events_in_reco[t.name][sideband] * alpha)[in_sideband] for t in topologies)
        weight_migrating = sum((events_in_reco[t.name]["SR"] * alpha)[in_sideband] for t in topologies)
        result["sidebands"][sideband] = {
            "share_of_recoSR": _share(events_in_reco, topologies, in_sideband),
            "leverage": _leverage(events_in_reco, topologies, in_sideband, gen_masks["SR"], alpha),
            "sigma_ratio": sigma_sideband / sigma_ref,
            "impact": abs(covariance[0, index]) / sigma_sideband / sigma_ref,
            "correlation": covariance[0, index] / (sigma_f * sigma_sideband),
            "dtilde_measuring": _weighted_mean(dtilde[in_sideband], weight_measuring),
            "dtilde_migrating": _weighted_mean(dtilde[in_sideband], weight_migrating),
            "cost_nonuniformity": cost,
            "share_per_topology": [_share(events_in_reco, [t], in_sideband) for t in topologies],
        }
    result["cost_nonuniformity"] = math.sqrt(sum(c ** 2 for c in nonuniformity_costs))

    # ---- cost 3: a fixed sideband whose true f is f_alt instead of 0 ----
    fixed_costs = []
    for sideband in fixed_sidebands:
        in_sideband = gen_masks[sideband]
        shift = np.array([c.asymmetry_shift(in_sideband, alpha, settings.f_alt * np.ones_like(alpha)) for c in channels])
        fixed_costs.append(abs(bias_on_parameters(covariance, jacobian, events, shift)[0]) / settings.sigma_f)
        result["sidebands"][sideband] = {
            "share_of_recoSR": _share(events_in_reco, topologies, in_sideband),
            "leverage": _leverage(events_in_reco, topologies, in_sideband, gen_masks["SR"], alpha),
            "cost_fixed": fixed_costs[-1],
            "share_per_topology": [_share(events_in_reco, [t], in_sideband) for t in topologies],
        }
    result["cost_SB2"] = math.sqrt(sum(c ** 2 for c in fixed_costs))

    # ---- the figure of merit (doc sec. 7) ----
    result["Q"] = math.sqrt(result["cost_stat"] ** 2 + result["cost_nonuniformity"] ** 2 + result["cost_SB2"] ** 2)
    return result


def _share(events_in_reco, topologies, gen_mask):
    """fraction of the reco-SR events (of the given topologies) generated in gen_mask"""
    in_mask = sum(events_in_reco[t.name]["SR"][gen_mask].sum() for t in topologies)
    total = sum(events_in_reco[t.name]["SR"].sum() for t in topologies)
    return in_mask / total if total > 0 else 0.


def _leverage(events_in_reco, topologies, gen_mask, gen_sr_mask, alpha):
    """shift of the (summed) reco-SR asymmetry per unit f_X, relative to per unit f"""
    numerator = sum((events_in_reco[t.name]["SR"] * alpha)[gen_mask].sum() for t in topologies)
    denominator = sum((events_in_reco[t.name]["SR"] * alpha)[gen_sr_mask].sum() for t in topologies)
    return numerator / denominator if denominator else 0.


def _weighted_mean(values, weights):
    """Weighted mean; NaN when the weights sum to ~0 (alpha changes sign inside the region)."""
    total = weights.sum()
    if np.abs(weights).sum() == 0 or abs(total) < 1e-9 * np.abs(weights).sum():
        return float("nan")
    return (weights * values).sum() / total


# =================================================================================================================== #
#                                          Step 5: scan, report, csv                                                  #
# =================================================================================================================== #
def value_range(minimum, maximum, step):
    n_steps = int(round((maximum - minimum) / step))
    return [round(minimum + i * step, 6) for i in range(n_steps + 1)]


def finite_or_inf(x):
    return x if math.isfinite(x) else float("inf")


def header(topologies):
    per_topology = " ".join("%8s" % ("sh_" + t.name.replace("Resolved_", "R_")[:6]) for t in topologies)
    return ("  m_lo     c |      Q   stat  nonun   SB2 | SB1: share %s  lever  sig_X impact  corr  D~meas D~migr | SB2: share  lever"
            % per_topology)


def format_row(result, comment=""):
    b = result["boundary"]
    head = "%6.0f %5.2f | %6.3f %6.3f %6.3f %5.3f |" % (b.m_lo, b.c, result["Q"], result["cost_stat"], result["cost_nonuniformity"], result["cost_SB2"])
    sb1, sb2 = result["sidebands"].get("SB1"), result["sidebands"].get("SB2")
    if sb1:
        per_topology = " ".join("%8.3f" % s for s in sb1["share_per_topology"])
        sb1_text = "       %5.3f %s %6.3f %6.2f %6.3f %5.2f %7.3f %6.3f |" % (sb1["share_of_recoSR"], per_topology, sb1["leverage"],
                                                                           sb1["sigma_ratio"], sb1["impact"], sb1["correlation"],
                                                                           sb1["dtilde_measuring"], sb1["dtilde_migrating"])
    else:
        sb1_text = "  (not measurable) |"
    sb2_text = "       %5.3f %6.3f" % (sb2["share_of_recoSR"], sb2["leverage"]) if sb2 else ""
    return head + sb1_text + sb2_text + ("  " + comment if comment else "")


def csv_columns(topologies):
    columns = ["m_lo", "c_hi", "c_strip", "Q", "cost_stat", "cost_nonuniformity", "cost_SB2", "sigma_ratio",
               "SB1_share", "SB1_L", "SB1_s", "SB1_rho", "SB1_corr", "SB1_D_meas", "SB1_D_mig", "SB2_share", "SB2_L"]
    columns += ["SB1_share_%s" % t.name for t in topologies]
    return columns


def csv_row(result, topologies):
    b = result["boundary"]
    sb1, sb2 = result["sidebands"].get("SB1", {}), result["sidebands"].get("SB2", {})
    # c_hi = c_strip = c: the csv format of scanSidebandRegions.py, so plotSidebandScan.py reads both
    values = [b.m_lo, b.c, b.c, result["Q"], result["cost_stat"], result["cost_nonuniformity"], result["cost_SB2"], result["sigma_ratio"],
              sb1.get("share_of_recoSR", 0), sb1.get("leverage", 0), sb1.get("sigma_ratio", 0), sb1.get("impact", 0),
              sb1.get("correlation", 0), sb1.get("dtilde_measuring", 0), sb1.get("dtilde_migrating", 0),
              sb2.get("share_of_recoSR", 0), sb2.get("leverage", 0)]
    values += sb1.get("share_per_topology", [0] * len(topologies))
    return ",".join("%.6g" % v for v in values)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("map", help="strength-map ROOT file (StrengthMaps_UL18.root)")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--migration-dir", help="Analysis output directory, {lep} is replaced by the channel (after the rerun)")
    source.add_argument("--migration-file", help="output of makeMigrationFromTree.py (before the rerun)")
    parser.add_argument("--topologies", nargs="+", default=["Merged", "Resolved_Chi2lt30_Njet4plus"],
                        help="topologies fitted together; folder Migration_<topology>")
    parser.add_argument("--folder-pattern", default="Migration_{topo}")
    parser.add_argument("--channels", nargs="+", default=["muon", "electron"])
    parser.add_argument("--year", default="UL18")
    parser.add_argument("--map-folder", default="StrengthMaps")
    parser.add_argument("--observable", default="cHel_P3n")
    # the three numbers that set the costs (doc sec. 7)
    parser.add_argument("--sigma-f", type=float, required=True,
                        help="expected sigma(f) of the fit with ALL these topologies (Combine); converts biases into units of sigma(f)")
    parser.add_argument("--f-ref", type=float, default=0.189, help="non-uniformity of the true f inside a sideband, in units of f")
    parser.add_argument("--f-alt", type=float, default=1.0, help="true f in the fixed SB2 for its cost (1 = no spin correlation)")
    parser.add_argument("--float-sb2", action="store_true", help="give SB2 its own free parameter and channels")
    # the grid of boundaries
    parser.add_argument("--m-lo", type=float, nargs=3, default=[300., 775., 25.], metavar=("MIN", "MAX", "STEP"))
    parser.add_argument("--c", type=float, nargs=3, default=[0.40, 1.00, 0.05], metavar=("MIN", "MAX", "STEP"),
                        help="SB1 |cos theta*| edge")
    parser.add_argument("--top", type=int, default=20)
    parser.add_argument("--csv", default="scanSidebandRegionsResolved.csv")
    settings = parser.parse_args()

    # ---- inputs ----
    strength_map = StrengthMap(settings.map, settings.map_folder, settings.observable)
    topologies = [Topology(name, settings, strength_map) for name in settings.topologies]

    # ---- the grid ----
    boundaries = [SidebandBoundary(m_lo, c) for m_lo in value_range(*settings.m_lo) for c in value_range(*settings.c)]
    results = [evaluate_boundary(b, strength_map, topologies, settings) for b in boundaries]
    results.sort(key=lambda r: finite_or_inf(r["Q"]))

    # ---- report ----
    source_text = settings.migration_file or settings.migration_dir
    print("strength map %s, migration from %s" % (settings.map, source_text))
    total_yield = sum(t.selected_yield for t in topologies)
    for t in topologies:
        print("  topology %-30s selected (weighted) %10.1f  = %5.1f%% of the total" % (t.name, t.selected_yield, 100. * t.selected_yield / total_yield))
    print("SB1 = not SR, m_tt > m_lo, |cos| < c;  SB2 = the rest, %s" % ("floated" if settings.float_sb2 else "fixed at SM"))
    print("sigma(f) = %g, f_ref = %g, f_alt = %g;  Q = sqrt(stat^2 + nonun^2 + SB2^2), units of sigma(f)"
          % (settings.sigma_f, settings.f_ref, settings.f_alt))
    print("share = fraction of reco-SR events from the region (all topologies, then per topology), lever = shift of the reco SR")
    print("per unit f_X / per unit f, sig_X = sigma(f_X)/sigma_ref, impact = shift of f for 1 sigma of f_X / sigma_ref,")
    print("corr = correlation(f, f_X), D~meas / D~migr = n*alpha-weighted <D~> of the events that measure f_X / migrate\n")

    print("best %d of %d boundaries:" % (min(settings.top, len(results)), len(results)))
    print(header(topologies))
    for result in results[:settings.top]:
        print(format_row(result))

    print("\nPareto front (no other boundary has both a smaller stat cost and a smaller assumption cost):")
    print(header(topologies))

    def assumption_cost(r):
        return math.hypot(r["cost_nonuniformity"], r["cost_SB2"])
    best_assumption_cost = float("inf")
    for result in sorted(results, key=lambda r: (finite_or_inf(r["cost_stat"]), assumption_cost(r))):
        if assumption_cost(result) < best_assumption_cost - 1e-12:
            print(format_row(result))
            best_assumption_cost = assumption_cost(result)

    print("\nreference boundaries:")
    print(header(topologies))
    for (m_lo, c), comment in [((600., 0.6), "limited sideband"), ((strength_map.mtt_min, 1.0), "full SR complement"),
                               ((500., 0.8), "500 / 0.8"), ((500., 0.9), "500 / 0.9")]:
        print(format_row(evaluate_boundary(SidebandBoundary(m_lo, c), strength_map, topologies, settings), comment))

    with open(settings.csv, "w") as csv_file:
        csv_file.write("# sigma_f=%g f_ref=%g f_alt=%g float_sb2=%d topologies=%s\n"
                       % (settings.sigma_f, settings.f_ref, settings.f_alt, settings.float_sb2, "+".join(settings.topologies)))
        csv_file.write(",".join(csv_columns(topologies)) + "\n")
        for result in results:
            if math.isfinite(result["Q"]):
                csv_file.write(csv_row(result, topologies) + "\n")
    print("\nall boundaries: %s" % settings.csv)


if __name__ == "__main__":
    main()
