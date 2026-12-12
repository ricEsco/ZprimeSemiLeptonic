#pragma once

#include "UHH2/core/include/Hists.h"
#include "UHH2/core/include/Event.h"
#include "UHH2/ZprimeSemiLeptonic/include/EntanglementRegions.h"

#include <cmath>
#include <string>

#include <TH1F.h>
#include <TH2F.h>

/*
Gen <-> reco migration study of the boosted-central signal region (SR: m_tt > 800 GeV and |cos theta*| < 0.4),
its sideband and the rest of phase space (entanglement::RegionDefinition, EntanglementRegions.h).

Base truth: gen l+jets events (TTbarGen::IsSemiLeptonicDecay(): e/mu/tau + jets, branch gen_semilep == 1).
Events that are not gen l+jets are only counted (gen_category), never put in the migration maps.

Two kinds of folder, booked by ZprimeAnalysisModule:
  efficiency folder (fill_reco = false), filled BEFORE any selection   -> "Migration_Gen"
      gen-level counts of the full sample: gen_M_tt, gen_cosThetaStar, gen_region
  migration folder  (fill_reco = true),  filled in the selected region -> "Migration_Merged"
      the same gen counts (selection efficiency = selected / Migration_Gen, per gen bin) plus
      M_tt_gen_vs_reco             : x = gen m_tt,         y = reco m_tt         (25 GeV, 300-2000: strength-map binning)
      cosThetaStar_gen_vs_reco     : x = gen cos theta*,   y = reco cos theta*   (0.05, -1 to 1:   strength-map binning)
      Region_gen_vs_reco           : x = gen region,       y = reco region       (3 x 3: Outside, Sideband, SR)
      region_definition            : the region edges used (bin 1: SR m_tt min, 2: SR |cos| max,
                                     3: sideband m_tt min, 4: sideband |cos| max), for the plotting script
  Purity     = (gen in, reco in) / (reco in)
  Stability  = (gen in, reco in) / (gen in)          [within the selected region]
  Migrated-in events: (gen out, reco in)  -> these keep NoSC weight 1 (EntanglementNoSCReweighting)

Gen inputs : gen_M_tt, gen_cosThetaStar, gen_semilep (EntanglementGenOutput)
Reco inputs: M_tt, cos_PosTop_beam (SpinCorrelations; cos theta* of the top in the ttbar CM frame,
             same definition as the gen cos theta*, |cos theta*| is identical for top and antitop)
Filled for MC only; the under/overflow of the 2D maps keeps the events outside the 300-2000 GeV range.
*/
class ZprimeSemiLeptonicMigrationHists: public uhh2::Hists {
public:
  ZprimeSemiLeptonicMigrationHists(uhh2::Context& ctx, const std::string& dirname,
                                   const entanglement::RegionDefinition& regions, bool fill_reco);
  virtual void fill(const uhh2::Event& event) override;

private:
  bool is_mc, fill_reco_;
  entanglement::RegionDefinition regions_;

  uhh2::Event::Handle<float> h_gen_mtt, h_gen_cosTS;
  uhh2::Event::Handle<int>   h_gen_semilep;
  uhh2::Event::Handle<float> h_reco_mtt, h_reco_cosTS;

  // gen-level counts (efficiency numerator / denominator)
  TH1F *gen_category;       // 0: gen l+jets, 1: not gen l+jets (dileptonic, all-hadronic, not ttbar)
  TH1F *gen_M_tt, *gen_cosThetaStar;
  TH1F *gen_region;         // 0: Outside, 1: Sideband, 2: SR
  TH1F *region_definition;  // region edges (filled once per job; divide by the number of jobs after hadd)
  bool  definition_filled = false;

  // migration (reco folder only)
  TH2F *M_tt_gen_vs_reco, *cosThetaStar_gen_vs_reco, *Region_gen_vs_reco;
  TH1F *reco_M_tt_genInSR, *reco_M_tt_genOutSR; // reco m_tt split by gen SR membership
};
