#include "../include/cosmetics.h"
#include "../include/Tools.h"
#include <TString.h>
#include <iostream>
#include <iomanip>
#include <TFile.h>
#include <TH1.h>
#include <TKey.h>
#include <TSystem.h>

using namespace std;

// Top-mistag scale factor from the <step>_Mistag folders of the (hadded) Analysis output, produced with
// fill_MistagHists = true and apply_TopMistagSF = false:
//   eff(data) = (data_tagged - genuine tops of TTbar/ST, tagged) / (data - genuine tops of TTbar/ST)
//   eff(MC)   = non-top (light) jets of WJets + TTbar + ST + DY [+ QCD]: tagged / all
//   SF        = eff(data) / eff(MC)
// using the leading AK8 jet with pT > 400 GeV (pt_AK8jet1 / pt_AK8Topjet1 / pt_AK8Lightjet1 [_tagged]).
//
//   root -l -b -q 'mistag.cc("<dir with hadded files>")'                  // EndOfBaselineSelection_Mistag
//   root -l -b -q 'mistag.cc("<dir>", "Btags1_Mistag")'                   // one step, with all yields
//   root -l -b -q 'mistag.cc("<dir>", "all")'                             // table for every step

struct MistagFiles { TFile *DATA, *TTbar, *WJets, *ST, *DY, *QCD; };
struct MistagResult { double eff_data, eff_mc, eff_mc_qcd, sf, sf_qcd; bool ok; };

double integral(TFile* f, const TString& folder, const TString& name){
  TH1* h = (TH1*) f->Get(folder + "/" + name);
  if(!h){ cout << "  missing " << folder << "/" << name << " in " << f->GetName() << endl; return 0.; }
  return h->Integral(0, h->GetNbinsX() + 1);   // all jets of the step, including pT beyond the histogram range
}

MistagResult mistag_step(MistagFiles& f, const TString& folder, bool verbose){
  double n_DATA          = integral(f.DATA,  folder, "pt_AK8jet1");
  double n_DATA_tagged   = integral(f.DATA,  folder, "pt_AK8jet1_tagged");

  double n_TTbar_t        = integral(f.TTbar, folder, "pt_AK8Topjet1");
  double n_TTbar_l        = integral(f.TTbar, folder, "pt_AK8Lightjet1");
  double n_TTbar_t_tagged = integral(f.TTbar, folder, "pt_AK8Topjet1_tagged");
  double n_TTbar_l_tagged = integral(f.TTbar, folder, "pt_AK8Lightjet1_tagged");

  double n_ST_t        = integral(f.ST, folder, "pt_AK8Topjet1");
  double n_ST_l        = integral(f.ST, folder, "pt_AK8Lightjet1");
  double n_ST_t_tagged = integral(f.ST, folder, "pt_AK8Topjet1_tagged");
  double n_ST_l_tagged = integral(f.ST, folder, "pt_AK8Lightjet1_tagged");

  double n_WJets        = integral(f.WJets, folder, "pt_AK8jet1");
  double n_WJets_tagged = integral(f.WJets, folder, "pt_AK8jet1_tagged");
  double n_DY           = integral(f.DY,    folder, "pt_AK8jet1");
  double n_DY_tagged    = integral(f.DY,    folder, "pt_AK8jet1_tagged");
  double n_QCD          = integral(f.QCD,   folder, "pt_AK8jet1");
  double n_QCD_tagged   = integral(f.QCD,   folder, "pt_AK8jet1_tagged");

  if(verbose){
    cout << "Number of leading AK8jets DATA         = " << n_DATA    << "   tagged = " << n_DATA_tagged << endl;
    cout << "Number of leading AK8jets TTbar t      = " << n_TTbar_t << "   tagged = " << n_TTbar_t_tagged << endl;
    cout << "Number of leading AK8jets ST t         = " << n_ST_t    << "   tagged = " << n_ST_t_tagged << endl;
    cout << "Number of leading AK8jets TTbar l      = " << n_TTbar_l << "   tagged = " << n_TTbar_l_tagged << endl;
    cout << "Number of leading AK8jets ST l         = " << n_ST_l    << "   tagged = " << n_ST_l_tagged << endl;
    cout << "Number of leading AK8jets WJets        = " << n_WJets   << "   tagged = " << n_WJets_tagged << endl;
    cout << "Number of leading AK8jets DY           = " << n_DY      << "   tagged = " << n_DY_tagged << endl;
    cout << "Number of leading AK8jets QCD          = " << n_QCD     << "   tagged = " << n_QCD_tagged << endl;
  }

  MistagResult r;
  const double den_data = n_DATA - n_TTbar_t - n_ST_t;
  const double den_mc   = n_WJets + n_TTbar_l + n_ST_l + n_DY;
  r.ok = den_data > 0 && den_mc > 0;
  r.eff_data   = r.ok ? (n_DATA_tagged - n_TTbar_t_tagged - n_ST_t_tagged) / den_data : 0.;
  r.eff_mc     = r.ok ? (n_WJets_tagged + n_TTbar_l_tagged + n_ST_l_tagged + n_DY_tagged) / den_mc : 0.;
  r.eff_mc_qcd = r.ok ? (n_WJets_tagged + n_TTbar_l_tagged + n_ST_l_tagged + n_DY_tagged + n_QCD_tagged) / (den_mc + n_QCD) : 0.;
  r.sf     = (r.ok && r.eff_mc > 0)     ? r.eff_data / r.eff_mc     : 0.;
  r.sf_qcd = (r.ok && r.eff_mc_qcd > 0) ? r.eff_data / r.eff_mc_qcd : 0.;
  return r;
}

void mistag(TString file_dir = "/data/dust/group/cms/zprime-uhh/Analysis_SC/UL18/Mistag/",
            TString folder = "EndOfBaselineSelection_Mistag", TString year_tag = "UL18"){

  MistagFiles f;
  f.DATA  = TFile::Open(file_dir + "/uhh2.AnalysisModuleRunner.DATA.DATA.root", "READ");
  f.TTbar = TFile::Open(file_dir + "/uhh2.AnalysisModuleRunner.MC.TTbar.root", "READ");
  f.WJets = TFile::Open(file_dir + "/uhh2.AnalysisModuleRunner.MC.WJets.root", "READ");
  f.ST    = TFile::Open(file_dir + "/uhh2.AnalysisModuleRunner.MC.ST.root", "READ");
  f.DY    = TFile::Open(file_dir + "/uhh2.AnalysisModuleRunner.MC.DY.root", "READ");
  f.QCD   = TFile::Open(file_dir + "/uhh2.AnalysisModuleRunner.MC.QCD.root", "READ");
  if(!f.DATA || !f.TTbar || !f.WJets || !f.ST || !f.DY || !f.QCD){ cout << "cannot open the input files in " << file_dir << endl; return; }

  // SF currently applied by TopMistagScaleFactor, for comparison
  const char* cmssw_base = gSystem->Getenv("CMSSW_BASE");
  TFile* f_sf = cmssw_base ? TFile::Open(TString(cmssw_base) + "/src/UHH2/ZprimeSemiLeptonic/data/top_mistag_scale_factors.root", "READ") : nullptr;
  if(!f_sf) cout << "(current SF not shown: run after cmsenv to read data/top_mistag_scale_factors.root)" << endl;
  if(f_sf && f_sf->Get(year_tag)){
    TH1* h = (TH1*) f_sf->Get(year_tag);
    cout << "Current SF (" << year_tag << ", data/top_mistag_scale_factors.root) = " << h->GetBinContent(1) << " +- " << h->GetBinError(1) << endl;
  }
  if(f_sf) f_sf->Close();

  if(folder != "all"){
    cout << "--- " << folder << " ---" << endl;
    MistagResult r = mistag_step(f, folder, true);
    cout << "Efficiency DATA      = " << r.eff_data << endl;
    cout << "Efficiency MC        = " << r.eff_mc << endl;
    cout << "Efficiency MC wQCD   = " << r.eff_mc_qcd << endl;
    cout << "SF      = " << r.sf << endl;
    cout << "SF wQCD = " << r.sf_qcd << endl;
  }
  else{
    // every <step>_Mistag folder, in the order of the selection
    cout << left << setw(38) << "step" << right << setw(12) << "eff(data)" << setw(12) << "eff(MC)" << setw(13) << "eff(MC+QCD)"
         << setw(10) << "SF" << setw(10) << "SF wQCD" << endl;
    TIter next(f.DATA->GetListOfKeys());
    while(TKey* key = (TKey*) next()){
      TString name = key->GetName();
      if(!name.EndsWith("_Mistag")) continue;
      MistagResult r = mistag_step(f, name, false);
      cout << left << setw(38) << name << right << fixed << setprecision(4);
      if(r.ok) cout << setw(12) << r.eff_data << setw(12) << r.eff_mc << setw(13) << r.eff_mc_qcd << setw(10) << r.sf << setw(10) << r.sf_qcd << endl;
      else     cout << "   (no leading AK8 jet with pT > 400 GeV at this step)" << endl;
      cout.unsetf(ios::fixed);
    }
  }

  delete f.DATA; delete f.TTbar; delete f.WJets; delete f.ST; delete f.DY; delete f.QCD;
}
