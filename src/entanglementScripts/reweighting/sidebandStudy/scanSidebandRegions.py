"""
scanSidebandRegions.py -- choose the sideband (SB1) boundaries by minimising the figure of merit Q.
The derivation of everything computed here is in docs/sidebandScan_Q.pdf; the section numbers in the comments
("doc sec. N") point there.

THE QUESTION
  The fit measures the NoSC fraction f in the gen signal region (gen SR: m_tt > 800 GeV, |cos theta*| < 0.4).
  Some reco-SR events were generated outside the gen SR ("migrated in"). Their spin correlation is described by
  sideband parameters instead of f:
      SB1 (floated, parameter f_SB1): not SR, m_tt > m_lo, |cos theta*| < c_band below 800 GeV and < c_strip above it
      SB2 (fixed at SM, f_SB2 = 0):   everything else
  Where should the SB1 boundaries (m_lo, c_band, c_strip) be?

THE ANSWER THIS SCRIPT GIVES
  For every boundary in a grid it predicts, from gen-level inputs only, three ways the sidebands can hurt f:
    cost_stat            floating f_SB1 widens sigma(f)                                       (doc sec. 4)
    cost_nonuniformity   f_SB1 is one number, but the true NoSC fraction may vary across SB1  (doc sec. 5)
    cost_SB2             f_SB2 is fixed at 0, but the truth there may be f_SB2 = f_alt        (doc sec. 6)
  all in units of sigma(f), and adds them in quadrature: Q = sqrt(cost_stat^2 + cost_nonuniformity^2 + cost_SB2^2).
  The best boundary has the smallest Q.

HOW (doc sec. 2-3)
  1. The strength map gives, per gen cell (m_tt, cos theta*), the number of generated events and alpha.
  2. The Merged migration histograms give the selection efficiency and P(reco cell | gen cell).
     -> expected selected events of every gen cell in every reco region.
  3. Each reco region in the fit is treated as a counting measurement of the asymmetry of sign(O). Its expectation is
     linear in the NoSC parameters, so the Fisher information matrix of (f, f_SB1) follows in closed form.
     Inverting it gives sigma(f) and the correlations; linear error propagation gives the biases.

Inputs (both already produced by the analysis):
  strength map    StrengthMaps/alpha_<obs> (TProfile2D) from the Preselection, inclusive gen level
  migration       Migration_Merged/{M_tt_gen_vs_reco, cosThetaStar_gen_vs_reco, gen_M_tt, gen_cosThetaStar}
                  of TTToSemiLeptonic in the Analysis output, summed over the lepton channels

Usage:
  python3 scanSidebandRegions.py StrengthMaps_UL18.root --migration-dir "/data/dust/.../{lep}/workdir_Analysis_UL18_{lep}/"
  python3 scanSidebandRegions.py ... --sigma-f 0.189 --f-ref 0.1 --f-alt 1.0     # the three inputs of the costs
  python3 scanSidebandRegions.py ... --float-sb2                                # also float f_SB2 (doc sec. 6)
Output: the best boundaries, the trade-off (Pareto) front, reference boundaries, and a csv of every boundary
(read by plotSidebandScan.py).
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


class Migration:
    """Selection efficiency and migration probabilities of the Merged topology (TTToSemiLeptonic, all channels)."""

    HISTOGRAMS = ["M_tt_gen_vs_reco", "cosThetaStar_gen_vs_reco", "gen_M_tt", "gen_cosThetaStar"]

    def __init__(self, directory_pattern, channels, year, folder, n_mtt_bins, n_cos_bins):
        summed = self._sum_histograms(directory_pattern, channels, year, folder)
        mtt_matrix, cos_matrix = summed["M_tt_gen_vs_reco"], summed["cosThetaStar_gen_vs_reco"]
        if mtt_matrix.GetNbinsX() != n_mtt_bins or cos_matrix.GetNbinsX() != n_cos_bins:
            raise SystemExit("migration binning (%d x %d) differs from the strength map (%d x %d)"
                             % (mtt_matrix.GetNbinsX(), cos_matrix.GetNbinsX(), n_mtt_bins, n_cos_bins))

        # P(reco m_tt bin | gen m_tt bin): rows = gen (bins + overflow), columns = reco (underflow + bins + overflow)
        gen_mtt_bins = list(range(1, n_mtt_bins + 2))
        reco_mtt_bins = list(range(0, n_mtt_bins + 2))
        counts = np.array([[mtt_matrix.GetBinContent(g, r) for r in reco_mtt_bins] for g in gen_mtt_bins])
        self.prob_reco_mtt_given_gen = counts / np.maximum(counts.sum(axis=1, keepdims=True), 1e-30)

        # P(reco cos bin | gen cos bin): cos theta* cannot leave [-1, 1]
        cos_bins = list(range(1, n_cos_bins + 1))
        counts = np.array([[cos_matrix.GetBinContent(g, r) for r in cos_bins] for g in cos_bins])
        self.prob_reco_cos_given_gen = counts / np.maximum(counts.sum(axis=1, keepdims=True), 1e-30)

        # selected events (weighted) vs gen m_tt and gen cos theta*: numerators of the selection efficiency
        gen_mtt = summed["gen_M_tt"]
        self.selected_vs_gen_mtt = np.array([gen_mtt.GetBinContent(i) for i in gen_mtt_bins])
        self.selected_vs_gen_cos = np.array([summed["gen_cosThetaStar"].GetBinContent(j) for j in cos_bins])

    def _sum_histograms(self, directory_pattern, channels, year, folder):
        summed = {}
        self.n_files = 0
        for lepton in channels:
            directory = directory_pattern.format(lep=lepton)
            files = sorted(glob.glob(os.path.join(directory, "uhh2.AnalysisModuleRunner.MC.TTToSemiLeptonic_%s_[0-9]*.root" % year)))
            if not files:
                raise SystemExit("no TTToSemiLeptonic outputs in %s" % directory)
            for path in files:
                root_file = ROOT.TFile.Open(path)
                for name in self.HISTOGRAMS:
                    histogram = root_file.Get("%s/%s" % (folder, name))
                    if not histogram:
                        raise SystemExit("%s/%s missing in %s" % (folder, name, path))
                    if name in summed:
                        summed[name].Add(histogram)
                    else:
                        summed[name] = histogram.Clone("summed_" + name)
                        summed[name].SetDirectory(0)
                root_file.Close()
                self.n_files += 1
        return summed


def expected_selected_events(strength_map, migration):
    """
    Expected selected events per gen cell = generated events x selection efficiency (doc sec. 2).
    The efficiency is only known as a function of gen m_tt and of gen cos theta* separately, so it is factorised:
        efficiency(m_tt, cos) ~ efficiency(m_tt) x efficiency(cos)        (assumption A1)
    The overall normalisation does not matter: every quantity used later is a ratio.
    """
    generated = strength_map.generated_events
    generated_vs_mtt = generated.sum(axis=1)
    generated_vs_cos = generated.sum(axis=0)
    efficiency_vs_mtt = np.divide(migration.selected_vs_gen_mtt, generated_vs_mtt,
                                  out=np.zeros_like(generated_vs_mtt), where=generated_vs_mtt > 0)
    efficiency_vs_cos = np.divide(migration.selected_vs_gen_cos, generated_vs_cos,
                                  out=np.zeros_like(generated_vs_cos), where=generated_vs_cos > 0)
    return generated * efficiency_vs_mtt[:, None] * efficiency_vs_cos[None, :]


# =================================================================================================================== #
#                                 Step 2: the regions for one boundary choice                                         #
# =================================================================================================================== #
class SidebandBoundary:
    """
    SB1 = not SR and ( m_lo < m_tt < 800 GeV and |cos| < c_band     "band" below the SR
                       or m_tt > 800 GeV and |cos| < c_strip )      "strips" above and below the SR in cos theta*
    c_strip = c_band gives the simple shape "not SR, m_tt > m_lo, |cos| < c" (the limited sideband is 600 / 0.6 / 0.6);
    c_strip = 0.4 puts the strips into SB2.
    """

    def __init__(self, m_lo, c_band, c_strip):
        self.m_lo, self.c_band, self.c_strip = m_lo, c_band, c_strip

    def masks(self, mtt_centres, cos_centres):
        """Boolean arrays [mtt_bin, cos_bin] for SR, SB1 and SB2 on the grid given by the bin centres."""
        mtt, abs_cos = np.meshgrid(mtt_centres, np.abs(cos_centres), indexing="ij")
        signal_region = (mtt > SR_MTT_MIN) & (abs_cos < SR_ABS_COS_MAX)
        band = (mtt > self.m_lo) & (mtt < SR_MTT_MIN) & (abs_cos < self.c_band)
        strips = (mtt > SR_MTT_MIN) & (abs_cos < self.c_strip) & ~signal_region
        sideband_1 = band | strips
        sideband_2 = ~(signal_region | sideband_1)
        return {"SR": signal_region, "SB1": sideband_1, "SB2": sideband_2}

    def label(self):
        return "%g / %g / %g" % (self.m_lo, self.c_band, self.c_strip)


def events_in_reco_regions(selected_events, migration, reco_masks):
    """
    For every reco region R: the expected number of events of each gen cell that end up in R (doc sec. 2),
        events_in_reco[R][gen cell] = selected_events[gen cell] x P(reco cell in R | gen cell)
    with P(reco cell | gen cell) = P(reco m_tt | gen m_tt) x P(reco cos | gen cos)            (assumption A2)
    Summing over reco cells in R is a matrix product: P_mtt @ mask_R @ P_cos^T.
    """
    events_in_reco = {}
    for region, mask in reco_masks.items():
        prob_in_region = migration.prob_reco_mtt_given_gen @ mask.astype(float) @ migration.prob_reco_cos_given_gen.T
        events_in_reco[region] = selected_events * prob_in_region
    return events_in_reco


# =================================================================================================================== #
#                            Step 3: the linear model of the fit and its Fisher matrix                                #
# =================================================================================================================== #
# Model (doc sec. 3). In reco region R, the asymmetry of sign(O) of the selected ttbar events is
#     A_R = sum over gen cells b of  N_Rb * alpha_b * (1 - f_g(b)) / (2 N_R),   N_R = sum_b N_Rb (all gen cells)
# where N_Rb = events_in_reco[R][b] and f_g(b) is the NoSC parameter of the gen region g(b) the cell belongs to
# (f for the gen SR, f_SB1 for SB1, f_SB2 for SB2; a fixed region has f = 0).
# A_R is linear in the parameters, so its derivatives (the Jacobian) are constants:
#     dA_R / df_g = - sum over b in gen region g of N_Rb * alpha_b / (2 N_R)
# The measured asymmetry of N_R events has variance (1 - A_R^2) / N_R ~ 1 / N_R           (assumption A4)
# so the Fisher information matrix of the parameters is
#     F = J^T diag(N_R) J
# and by the Cramer-Rao bound the covariance of the fitted parameters is F^-1 (exact for a linear Gaussian model).

def fit_model(events_in_reco, gen_masks, alpha, fitted_regions, floated_regions):
    """
    Jacobian J[region, parameter] and the event counts N_R of the reco regions in the fit.
    fitted_regions:  reco regions that are channels of the fit       e.g. ["SR", "SB1"]
    floated_regions: gen regions with a free NoSC parameter          e.g. ["SR", "SB1"]  (SR <-> the POI f)
    """
    events_per_region = np.array([events_in_reco[region].sum() for region in fitted_regions])
    jacobian = np.zeros((len(fitted_regions), len(floated_regions)))
    for row, reco_region in enumerate(fitted_regions):
        for column, gen_region in enumerate(floated_regions):
            in_gen_region = gen_masks[gen_region]
            jacobian[row, column] = -(events_in_reco[reco_region] * alpha)[in_gen_region].sum() / (2. * events_per_region[row])
    return jacobian, events_per_region


def covariance_from_fisher(jacobian, events_per_region):
    """Covariance of the fitted parameters = inverse Fisher matrix; None if a parameter is not measurable."""
    fisher = jacobian.T @ np.diag(events_per_region) @ jacobian
    try:
        covariance = np.linalg.inv(fisher)
    except np.linalg.LinAlgError:
        return None
    if not np.all(np.isfinite(covariance)) or np.any(np.diag(covariance) <= 0):
        return None
    return covariance


def bias_on_parameters(covariance, jacobian, events_per_region, asymmetry_shift):
    """
    Linear error propagation (doc sec. 5): if the true asymmetries differ from the model by asymmetry_shift (one entry
    per fitted reco region) while the parameters are held at their true values, the fit moves the parameters by
        delta_theta = F^-1 J^T diag(N_R) asymmetry_shift
    (the weighted least-squares solution of the linear model). Returns delta_theta.
    """
    return covariance @ jacobian.T @ (events_per_region * asymmetry_shift)


# =================================================================================================================== #
#                                Step 4: the three costs for one boundary (doc sec. 4-7)                              #
# =================================================================================================================== #
def evaluate_boundary(boundary, strength_map, selected_events, migration, settings):
    gen_masks = boundary.masks(strength_map.gen_mtt_centres, strength_map.cos_centres)
    reco_masks = boundary.masks(strength_map.reco_mtt_centres, strength_map.cos_centres)
    events_in_reco = events_in_reco_regions(selected_events, migration, reco_masks)
    alpha, dtilde = strength_map.alpha, strength_map.dtilde

    # sideband regions that get a free parameter in the fit (and become channels of the fit)
    floated_sidebands = ["SB1", "SB2"] if settings.float_sb2 else ["SB1"]
    fixed_sidebands = [] if settings.float_sb2 else ["SB2"]
    fitted_regions = ["SR"] + floated_sidebands
    floated_regions = ["SR"] + floated_sidebands          # parameter 0 = f (gen SR), then f_SB1 (, f_SB2)

    result = {"boundary": boundary, "sidebands": {}}

    # ---- the reference: the SR channel alone with every sideband fixed (doc sec. 4) ----
    # sigma_ref^2 = 1 / (N_SR (dA_SR/df)^2): the precision of f if migration were perfectly known
    jacobian_sr_only, events_sr_only = fit_model(events_in_reco, gen_masks, alpha, ["SR"], ["SR"])
    sigma_ref = 1. / math.sqrt(events_sr_only[0] * jacobian_sr_only[0, 0] ** 2)

    # ---- the full model ----
    jacobian, events_per_region = fit_model(events_in_reco, gen_masks, alpha, fitted_regions, floated_regions)
    covariance = covariance_from_fisher(jacobian, events_per_region)
    if covariance is None:                                 # a sideband parameter cannot be measured
        result.update(Q=float("inf"), cost_stat=float("inf"), cost_nonuniformity=0., cost_SB2=0., sigma_ratio=float("inf"))
        return result
    sigma_f = math.sqrt(covariance[0, 0])

    # ---- cost 1: statistics (doc sec. 4) ----
    # floating the sidebands widens sigma(f) from sigma_ref to sigma_f; the extra part, added in quadrature:
    #     cost_stat = sqrt(sigma_f^2 - sigma_ref^2) / sigma_ref
    result["sigma_ratio"] = sigma_f / sigma_ref
    result["cost_stat"] = math.sqrt(max(result["sigma_ratio"] ** 2 - 1., 0.))

    # useful for the non-uniformity model: the n*alpha-weighted <D~> of the gen-SR events in the reco SR
    weight_sr = (events_in_reco["SR"] * alpha)[gen_masks["SR"]]
    mean_dtilde_sr = (weight_sr * dtilde[gen_masks["SR"]]).sum() / weight_sr.sum()
    result["mean_dtilde_SR"] = mean_dtilde_sr

    # ---- cost 2: non-uniformity of the true f inside each floated sideband (doc sec. 5) ----
    # Hypothesis: the true NoSC fraction in sideband cell b is  f_b = f_X + slope * D~_b,
    # with slope = f_ref / <D~>_SR (a cell with D~ = <D~>_SR differs by f_ref from one with D~ = 0).
    # The constant part f_X is absorbed by the fitted f_X; the slope part is not in the model and shifts every
    # asymmetry that contains sideband-X events by
    #     shift_R = - slope * sum over b in X of N_Rb * alpha_b * D~_b / (2 N_R)
    slope = settings.f_ref / mean_dtilde_sr
    nonuniformity_costs = []
    for index, sideband in enumerate(floated_sidebands, start=1):
        in_sideband = gen_masks[sideband]
        shift = np.array([-slope * (events_in_reco[region] * alpha * dtilde)[in_sideband].sum() / (2. * events)
                          for region, events in zip(fitted_regions, events_per_region)])
        bias_on_f = bias_on_parameters(covariance, jacobian, events_per_region, shift)[0]
        cost = abs(bias_on_f) / settings.sigma_f
        nonuniformity_costs.append(cost)

        # diagnostics that make the numbers interpretable (doc sec. 4-5)
        sigma_sideband = math.sqrt(covariance[index, index])
        weight_measuring = (events_in_reco[sideband] * alpha)[in_sideband]     # events that measure f_X (reco X)
        weight_migrating = (events_in_reco["SR"] * alpha)[in_sideband]         # events that migrate into the reco SR
        result["sidebands"][sideband] = {
            "share_of_recoSR": events_in_reco["SR"][in_sideband].sum() / events_in_reco["SR"].sum(),
            "leverage": jacobian[0, index] / jacobian[0, 0],
            "sigma_ratio": sigma_sideband / sigma_ref,
            "impact": abs(covariance[0, index]) / sigma_sideband / sigma_ref,
            "correlation": covariance[0, index] / (sigma_f * sigma_sideband),
            "dtilde_measuring": _weighted_mean(dtilde[in_sideband], weight_measuring),
            "dtilde_migrating": _weighted_mean(dtilde[in_sideband], weight_migrating),
            "cost_nonuniformity": cost,
        }
    result["cost_nonuniformity"] = math.sqrt(sum(c ** 2 for c in nonuniformity_costs))

    # ---- cost 3: a fixed sideband whose true f is f_alt instead of 0 (doc sec. 6) ----
    #     shift_R = - f_alt * sum over b in X of N_Rb * alpha_b / (2 N_R)
    fixed_costs = []
    for sideband in fixed_sidebands:
        in_sideband = gen_masks[sideband]
        shift = np.array([-settings.f_alt * (events_in_reco[region] * alpha)[in_sideband].sum() / (2. * events)
                          for region, events in zip(fitted_regions, events_per_region)])
        bias_on_f = bias_on_parameters(covariance, jacobian, events_per_region, shift)[0]
        fixed_costs.append(abs(bias_on_f) / settings.sigma_f)
        result["sidebands"][sideband] = {
            "share_of_recoSR": events_in_reco["SR"][in_sideband].sum() / events_in_reco["SR"].sum(),
            "leverage": -(events_in_reco["SR"] * alpha)[in_sideband].sum() / (2. * events_per_region[0]) / jacobian[0, 0],
            "cost_fixed": fixed_costs[-1],
        }
    result["cost_SB2"] = math.sqrt(sum(c ** 2 for c in fixed_costs))

    # ---- the figure of merit (doc sec. 7) ----
    result["Q"] = math.sqrt(result["cost_stat"] ** 2 + result["cost_nonuniformity"] ** 2 + result["cost_SB2"] ** 2)
    return result


def _weighted_mean(values, weights):
    """Weighted mean; NaN when the weights sum to ~0 (alpha changes sign inside the region)."""
    total = weights.sum()
    if abs(total) < 1e-9 * np.abs(weights).sum() or np.abs(weights).sum() == 0:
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


HEADER = ("  m_lo c_band c_strip |      Q   stat  nonun   SB2 | SB1: share  lever  sig_X impact  corr  D~meas D~migr |"
          " SB2: share  lever")


def format_row(result, comment=""):
    b = result["boundary"]
    head = "%6.0f %6.2f %7.2f | %6.3f %6.3f %6.3f %5.3f |" % (b.m_lo, b.c_band, b.c_strip, result["Q"], result["cost_stat"],
                                                            result["cost_nonuniformity"], result["cost_SB2"])
    sb1 = result["sidebands"].get("SB1")
    sb2 = result["sidebands"].get("SB2")
    sb1_text = ("       %5.3f %6.3f %6.2f %6.3f %5.2f %7.3f %6.3f |" % (sb1["share_of_recoSR"], sb1["leverage"], sb1["sigma_ratio"],
                                                                     sb1["impact"], sb1["correlation"], sb1["dtilde_measuring"],
                                                                     sb1["dtilde_migrating"]) if sb1 else "%57s |" % "(not measurable)")
    sb2_text = "       %5.3f %6.3f" % (sb2["share_of_recoSR"], sb2["leverage"]) if sb2 else ""
    return head + sb1_text + sb2_text + ("  " + comment if comment else "")


CSV_COLUMNS = ["m_lo", "c_hi", "c_strip", "Q", "cost_stat", "cost_nonuniformity", "cost_SB2", "sigma_ratio",
               "SB1_share", "SB1_L", "SB1_s", "SB1_rho", "SB1_corr", "SB1_D_meas", "SB1_D_mig",
               "SB2_share", "SB2_L"]


def csv_row(result):
    b = result["boundary"]
    sb1 = result["sidebands"].get("SB1", {})
    sb2 = result["sidebands"].get("SB2", {})
    values = [b.m_lo, b.c_band, b.c_strip, result["Q"], result["cost_stat"], result["cost_nonuniformity"], result["cost_SB2"],
              result["sigma_ratio"], sb1.get("share_of_recoSR", 0), sb1.get("leverage", 0), sb1.get("sigma_ratio", 0),
              sb1.get("impact", 0), sb1.get("correlation", 0), sb1.get("dtilde_measuring", 0), sb1.get("dtilde_migrating", 0),
              sb2.get("share_of_recoSR", 0), sb2.get("leverage", 0)]
    return ",".join("%.6g" % v for v in values)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("map", help="strength-map ROOT file (StrengthMaps_UL18.root)")
    parser.add_argument("--migration-dir", required=True, help="Analysis output directory, {lep} is replaced by the channel")
    parser.add_argument("--channels", nargs="+", default=["muon", "electron"])
    parser.add_argument("--year", default="UL18")
    parser.add_argument("--migration-folder", default="Migration_Merged")
    parser.add_argument("--map-folder", default="StrengthMaps")
    parser.add_argument("--observable", default="cHel_P3n")
    # the three numbers that set the costs (doc sec. 7)
    parser.add_argument("--sigma-f", type=float, default=0.189,
                        help="measured sigma(f) from Combine; converts the biases into units of sigma(f)")
    parser.add_argument("--f-ref", type=float, default=0.189,
                        help="non-uniformity of the true f inside a sideband, in units of f (default: 1 sigma(f))")
    parser.add_argument("--f-alt", type=float, default=1.0,
                        help="true f in the fixed SB2 for its cost (1 = no spin correlation)")
    parser.add_argument("--float-sb2", action="store_true", help="give SB2 its own free parameter and channel")
    # the grid of boundaries
    parser.add_argument("--m-lo", type=float, nargs=3, default=[300., 775., 25.], metavar=("MIN", "MAX", "STEP"))
    parser.add_argument("--c-band", type=float, nargs=3, default=[0.40, 1.00, 0.05], metavar=("MIN", "MAX", "STEP"))
    parser.add_argument("--c-strip", type=float, nargs=3, default=[0.40, 1.00, 0.05], metavar=("MIN", "MAX", "STEP"))
    parser.add_argument("--top", type=int, default=20, help="number of best boundaries printed")
    parser.add_argument("--csv", default="scanSidebandRegions.csv")
    settings = parser.parse_args()

    # ---- inputs ----
    strength_map = StrengthMap(settings.map, settings.map_folder, settings.observable)
    migration = Migration(settings.migration_dir, settings.channels, settings.year, settings.migration_folder,
                          strength_map.n_mtt_bins, strength_map.n_cos_bins)
    selected_events = expected_selected_events(strength_map, migration)

    # ---- the grid: strips never wider than the band (wider strips are not a shape we would use) ----
    boundaries = [SidebandBoundary(m_lo, c_band, c_strip)
                  for m_lo in value_range(*settings.m_lo)
                  for c_band in value_range(*settings.c_band)
                  for c_strip in value_range(*settings.c_strip)
                  if c_strip <= c_band + 1e-9]
    results = [evaluate_boundary(b, strength_map, selected_events, migration, settings) for b in boundaries]
    results.sort(key=lambda r: finite_or_inf(r["Q"]))

    # ---- report ----
    print("strength map %s, migration from %d files (%s, %s)" % (settings.map, migration.n_files,
                                                              settings.migration_folder, ", ".join(settings.channels)))
    print("SB1 = not SR, m_lo < m_tt < 800 & |cos| < c_band, or m_tt > 800 & |cos| < c_strip;  SB2 = the rest, %s"
          % ("floated" if settings.float_sb2 else "fixed at SM"))
    print("sigma(f) = %g, f_ref = %g, f_alt = %g;  Q = sqrt(stat^2 + nonun^2 + SB2^2), units of sigma(f)"
          % (settings.sigma_f, settings.f_ref, settings.f_alt))
    print("share = fraction of reco-SR events from the region, lever = shift of the reco SR per unit f_X / per unit f,")
    print("sig_X = sigma(f_X)/sigma_ref, impact = shift of f for a 1 sigma shift of f_X / sigma_ref, corr = correlation(f, f_X),")
    print("D~meas / D~migr = n*alpha-weighted <D~> of the events that measure f_X / that migrate into the reco SR\n")

    print("best %d of %d boundaries:" % (min(settings.top, len(results)), len(results)))
    print(HEADER)
    for result in results[:settings.top]:
        print(format_row(result))

    # the trade-off between statistics and assumptions: boundaries that no other boundary beats in both
    print("\nPareto front (no other boundary has both a smaller stat cost and a smaller assumption cost):")
    print(HEADER)
    def assumption_cost(r):
        return math.hypot(r["cost_nonuniformity"], r["cost_SB2"])
    best_assumption_cost = float("inf")
    for result in sorted(results, key=lambda r: (finite_or_inf(r["cost_stat"]), assumption_cost(r))):
        if assumption_cost(result) < best_assumption_cost - 1e-12:
            print(format_row(result))
            best_assumption_cost = assumption_cost(result)

    print("\nreference boundaries:")
    print(HEADER)
    full_control_region = strength_map.mtt_min
    for (m_lo, c_band, c_strip), comment in [((600., 0.6, 0.6), "limited sideband (fitted in Combine)"),
                                             ((full_control_region, 1.0, 1.0), "full control region (fitted in Combine)"),
                                             ((500., 0.8, 0.8), "500 / 0.8"), ((500., 0.9, 0.9), "500 / 0.9"),
                                             ((500., 0.8, 0.4), "500 / 0.8, strips in SB2")]:
        result = evaluate_boundary(SidebandBoundary(m_lo, c_band, c_strip), strength_map, selected_events, migration, settings)
        print(format_row(result, comment))

    with open(settings.csv, "w") as csv_file:
        csv_file.write("# sigma_f=%g f_ref=%g f_alt=%g float_sb2=%d\n" % (settings.sigma_f, settings.f_ref, settings.f_alt, settings.float_sb2))
        csv_file.write(",".join(CSV_COLUMNS) + "\n")
        for result in results:
            if math.isfinite(result["Q"]):
                csv_file.write(csv_row(result) + "\n")
    print("\nall boundaries: %s" % settings.csv)


if __name__ == "__main__":
    main()
