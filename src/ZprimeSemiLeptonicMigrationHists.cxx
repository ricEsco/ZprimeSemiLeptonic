#include "UHH2/ZprimeSemiLeptonic/include/ZprimeSemiLeptonicMigrationHists.h"

#include <cmath>

using namespace std;
using namespace uhh2;

namespace {
  // strength-map binning (StrengthMaps_<era>.root): 68 x 25 GeV in m_tt, 40 x 0.05 in cos theta*
  const int    kNbinsMtt = 68;
  const double kMttMin   = 300., kMttMax = 2000.;
  const int    kNbinsCos = 40;
  const double kCosMin   = -1.,  kCosMax = 1.;
}

ZprimeSemiLeptonicMigrationHists::ZprimeSemiLeptonicMigrationHists(Context& ctx, const string& dirname,
                                                                   const entanglement::RegionDefinition& regions, bool fill_reco):
  Hists(ctx, dirname), fill_reco_(fill_reco), regions_(regions){

  is_mc = (ctx.get("dataset_type") == "MC");

  h_gen_mtt     = ctx.get_handle<float>("gen_M_tt");
  h_gen_cosTS   = ctx.get_handle<float>("gen_cosThetaStar");
  h_gen_semilep = ctx.get_handle<int>("gen_semilep");
  if(fill_reco_){
    h_reco_mtt   = ctx.get_handle<float>("M_tt");
    h_reco_cosTS = ctx.get_handle<float>("cos_PosTop_beam");
  }

  ///////////////////////////////////////// gen-level counts /////////////////////////////////////////
  gen_category = book<TH1F>("gen_category", "gen decay category", 2, -0.5, 1.5);
  gen_category->GetXaxis()->SetBinLabel(1, "l+jets");
  gen_category->GetXaxis()->SetBinLabel(2, "not l+jets");

  gen_M_tt         = book<TH1F>("gen_M_tt",         "gen m_{t#bar{t}} [GeV]", kNbinsMtt, kMttMin, kMttMax);
  gen_cosThetaStar = book<TH1F>("gen_cosThetaStar", "gen cos#theta*",         kNbinsCos, kCosMin, kCosMax);
  gen_region       = book<TH1F>("gen_region",       "gen region",             3, -0.5, 2.5);
  for(int r = 0; r < 3; ++r) gen_region->GetXaxis()->SetBinLabel(r + 1, entanglement::region_name(r));

  region_definition = book<TH1F>("region_definition", "region edges", 4, 0.5, 4.5);
  region_definition->GetXaxis()->SetBinLabel(1, "SR m_tt min");
  region_definition->GetXaxis()->SetBinLabel(2, "SR |cos| max");
  region_definition->GetXaxis()->SetBinLabel(3, "SB m_tt min");
  region_definition->GetXaxis()->SetBinLabel(4, "SB |cos| max");

  ///////////////////////////////////////// migration maps ///////////////////////////////////////////
  if(fill_reco_){
    M_tt_gen_vs_reco = book<TH2F>("M_tt_gen_vs_reco", "x=gen m_{t#bar{t}} [GeV], y=reco m_{t#bar{t}} [GeV]",
                                  kNbinsMtt, kMttMin, kMttMax, kNbinsMtt, kMttMin, kMttMax);
    cosThetaStar_gen_vs_reco = book<TH2F>("cosThetaStar_gen_vs_reco", "x=gen cos#theta*, y=reco cos#theta*",
                                          kNbinsCos, kCosMin, kCosMax, kNbinsCos, kCosMin, kCosMax);
    Region_gen_vs_reco = book<TH2F>("Region_gen_vs_reco", "x=gen region, y=reco region", 3, -0.5, 2.5, 3, -0.5, 2.5);
    for(int r = 0; r < 3; ++r){
      Region_gen_vs_reco->GetXaxis()->SetBinLabel(r + 1, (string("gen ")  + entanglement::region_name(r)).c_str());
      Region_gen_vs_reco->GetYaxis()->SetBinLabel(r + 1, (string("reco ") + entanglement::region_name(r)).c_str());
    }

    reco_M_tt_genInSR  = book<TH1F>("reco_M_tt_genInSR",  "reco m_{t#bar{t}} [GeV], gen in SR",  kNbinsMtt, kMttMin, kMttMax);
    reco_M_tt_genOutSR = book<TH1F>("reco_M_tt_genOutSR", "reco m_{t#bar{t}} [GeV], gen out SR", kNbinsMtt, kMttMin, kMttMax);
  }
}

void ZprimeSemiLeptonicMigrationHists::fill(const Event& event){
  if(!is_mc) return;
  const double weight = event.weight;

  // region edges, once per job (unweighted)
  if(!definition_filled){
    region_definition->Fill(1, entanglement::RegionDefinition::kSRMttMin);
    region_definition->Fill(2, entanglement::RegionDefinition::kSRCosMax);
    region_definition->Fill(3, regions_.sb_mtt_min());
    region_definition->Fill(4, regions_.sb_cos_max());
    definition_filled = true;
  }

  // Base truth: gen l+jets. Everything else is only counted.
  const bool is_ljets = (event.get(h_gen_semilep) == 1);
  gen_category->Fill(is_ljets ? 0. : 1., weight);
  if(!is_ljets) return;

  // gen-level counts
  const double gen_mtt   = event.get(h_gen_mtt);
  const double gen_cosTS = event.get(h_gen_cosTS);
  const int    gen_reg   = regions_.classify(gen_mtt, gen_cosTS);
  const bool   gen_in    = (gen_reg == entanglement::kRegionSR);
  gen_M_tt->Fill(gen_mtt, weight);
  gen_cosThetaStar->Fill(gen_cosTS, weight);
  gen_region->Fill(gen_reg, weight);

  if(!fill_reco_) return;

  // reco: SpinCorrelations sets -10 if the ttbar system was not reconstructed
  const double reco_mtt   = event.get(h_reco_mtt);
  const double reco_cosTS = event.get(h_reco_cosTS);
  if(reco_mtt < 0. || std::fabs(reco_cosTS) > 1.) return;
  const int reco_reg = regions_.classify(reco_mtt, reco_cosTS);

  M_tt_gen_vs_reco->Fill(gen_mtt, reco_mtt, weight);
  cosThetaStar_gen_vs_reco->Fill(gen_cosTS, reco_cosTS, weight);
  Region_gen_vs_reco->Fill(gen_reg, reco_reg, weight);
  (gen_in ? reco_M_tt_genInSR : reco_M_tt_genOutSR)->Fill(reco_mtt, weight);
}
