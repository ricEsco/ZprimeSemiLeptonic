#pragma once

#include "UHH2/core/include/AnalysisModule.h"
#include "UHH2/core/include/Event.h"

#include <cmath>
#include <string>

/*
Phase-space regions in (m_tt, cos theta*) for the boosted entanglement measurement, used identically at gen and reco level.

  SR       : m_tt > 800 GeV and |cos theta*| < 0.4                           (fixed: same window as the gen observable
                                                                             cHel_P3n_Mtt800_Inf_cosThetaLT0p4 and the reco
                                                                             window in SpinCorrelations)
  Sideband : m_tt > SidebandMttMin and |cos theta*| < SidebandCosThetaMax, outside the SR
             (a frame around the SR; defaults 600 GeV and 0.6)
  Outside  : everything else

The sideband edges are read from the XML config (optional items, defaults above):
  <Item Name="SidebandMttMin"      Value="600."/>
  <Item Name="SidebandCosThetaMax" Value="0.6"/>
SidebandMttMin = 800 and SidebandCosThetaMax = 0.4 make the sideband empty (Outside = full complement of the SR).
Sideband + Outside is always the full complement of the SR, so both choices stay available offline.
*/
namespace entanglement {

  enum PhaseSpaceRegion : int {
    kRegionUndefined = -1, // gen: not l+jets / reco: ttbar system not reconstructed
    kRegionOutside   =  0,
    kRegionSideband  =  1,
    kRegionSR        =  2,
  };

  inline const char* region_name(int region){
    switch(region){
      case kRegionOutside:  return "Outside";
      case kRegionSideband: return "Sideband";
      case kRegionSR:       return "SR";
      default:              return "Undefined";
    }
  }

  class RegionDefinition {
  public:
    static constexpr double kSRMttMin = 800.;
    static constexpr double kSRCosMax = 0.4;

    explicit RegionDefinition(uhh2::Context& ctx);
    RegionDefinition(double sb_mtt_min, double sb_cos_max);

    int classify(double mtt, double cosTS) const {
      const double abs_cos = std::fabs(cosTS);
      if(mtt > kSRMttMin && abs_cos < kSRCosMax)    return kRegionSR;
      if(mtt > sb_mtt_min_ && abs_cos < sb_cos_max_) return kRegionSideband;
      return kRegionOutside;
    }

    double sb_mtt_min() const { return sb_mtt_min_; }
    double sb_cos_max() const { return sb_cos_max_; }

  private:
    void validate() const;
    double sb_mtt_min_, sb_cos_max_;
  };

}
