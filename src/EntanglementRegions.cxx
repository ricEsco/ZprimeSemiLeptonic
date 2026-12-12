#include "UHH2/ZprimeSemiLeptonic/include/EntanglementRegions.h"

#include <stdexcept>

using namespace std;
using namespace uhh2;

namespace entanglement {

  RegionDefinition::RegionDefinition(Context& ctx){
    const string mtt = ctx.get("SidebandMttMin", "600.");
    const string cos = ctx.get("SidebandCosThetaMax", "0.6");
    sb_mtt_min_ = stod(mtt);
    sb_cos_max_ = stod(cos);
    validate();
  }

  RegionDefinition::RegionDefinition(double sb_mtt_min, double sb_cos_max): sb_mtt_min_(sb_mtt_min), sb_cos_max_(sb_cos_max){
    validate();
  }

  // the sideband must enclose the SR: lower m_tt edge <= 800 GeV, upper |cos theta*| edge >= 0.4
  void RegionDefinition::validate() const {
    if(sb_mtt_min_ > kSRMttMin) throw runtime_error("RegionDefinition: SidebandMttMin must be <= 800 GeV");
    if(sb_cos_max_ < kSRCosMax || sb_cos_max_ > 1.) throw runtime_error("RegionDefinition: SidebandCosThetaMax must be in [0.4, 1]");
  }

}
