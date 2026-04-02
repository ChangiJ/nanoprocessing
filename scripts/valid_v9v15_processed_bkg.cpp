// g++ -std=c++17 -O2 -o valid_v9v15_processed_bkg valid_v9v15_processed_bkg.cpp $(root-config --cflags --libs)

#include "TEllipse.h"
#include "TCanvas.h"
#include "TDirectory.h"
#include "TBranch.h"
#include "TString.h"
#include "TLorentzVector.h"
#include "TChain.h"
#include "TObjString.h"
#include "TH3D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include <TSystem.h>

// JEC
#include "JetCorrectorParameters.h"
#include "JetCorrectionUncertainty.h"
#include "FactorizedJetCorrector.h"

// btag
#include "BTagCalibrationStandalone.h"

//#include "jetTools.h"
//#include "mcTools.h"
#include "lepTools.h"
#include "inJSON.h"
#include "utilities.h"

using namespace std;

void valid_v9v15_processed_bkg(TString year, TString mass)
{
  TH1::SetDefaultSumw2();

  TString process;
  //process = Form("QCD-4Jets_Bin-HT-1200to1500_TuneCP5_13p6TeV_madgraphMLM-pythia8");
  //process = Form("TT_TuneCP5_13p6TeV_powheg-pythia8");
  //process = Form("SMS-T1tbs_RPV_mGluino%s_TuneCP5_13p6TeV-madgraphMLM-pythia8", mass.Data());
  //process = Form("SMS-T1tbs_RPV_mGluino%s_TuneCP5_13TeV-madgraphMLM-pythia8", mass.Data());
  //process = Form("QCD-4Jets_HT-1500to2000_TuneCP5_13p6TeV_madgraphMLM-pythia8");
  
  TString process_lep, process_semi, process_had;

  process_lep = Form("TTto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8");
  process_semi = Form("TTtoLNu2Q_TuneCP5_13p6TeV_powheg-pythia8");
  process_had = Form("TTto4Q_TuneCP5_13p6TeV_powheg-pythia8");

  TChain *ch_v9 = new TChain("tree");
  TChain *ch_v9_tt = new TChain("tree");  // to add stitch_ht
  TChain *ch_v15_lep = new TChain("tree");
  TChain *ch_v15_semi = new TChain("tree");
  TChain *ch_v15_had = new TChain("tree");

  ch_v9_tt->Add("/data3/nanoprocessing/processed_241201/UL2018/TTJets_TuneCP5_13TeV-madgraphMLM-pythia8/*.root"); // to add stitch_ht
  ch_v9->Add("/data3/nanoprocessing/processed_241201/UL2018/TTJets_HT-600to800_TuneCP5_13TeV-madgraphMLM-pythia8/*.root");
  ch_v9->Add("/data3/nanoprocessing/processed_241201/UL2018/TTJets_HT-800to1200_TuneCP5_13TeV-madgraphMLM-pythia8/*.root");
  ch_v9->Add("/data3/nanoprocessing/processed_241201/UL2018/TTJets_HT-1200to2500_TuneCP5_13TeV-madgraphMLM-pythia8/*.root");
  ch_v9->Add("/data3/nanoprocessing/processed_241201/UL2018/TTJets_HT-2500toInf_TuneCP5_13TeV-madgraphMLM-pythia8/*.root");
  //ch_v9->Add(Form("/data3/trigeff_test/processed_250820_trigeff_mc/UL2018/SMS-T1tbs_RPV_mGluino%s_TuneCP5_13TeV-madgraphMLM-pythia8/*.root", mass.Data()));
  //ch_v9->Add(Form("/data3/trigeff_test/processed_250902_trigeff_mc/UL2018/QCD_HT1500to2000_TuneCP5_PSWeights_13TeV-madgraph-pythia8/*.root"));

  //vector<TString> files;
  //files = getFileListFromFile(Form("flist/processed/%s/flist_%s.txt", year.Data(), process.Data()));
  //for(int i=0; i<files.size(); i++) {
  //  ch_v15->Add(files.at(i));
  //}

  //===================================
  vector<TString> files_lep, files_semi, files_had;
  files_lep = getFileListFromFile(Form("flist/processed/%s/flist_%s.txt", year.Data(), process_lep.Data()));
  files_semi = getFileListFromFile(Form("flist/processed/%s/flist_%s.txt", year.Data(), process_semi.Data()));
  files_had = getFileListFromFile(Form("flist/processed/%s/flist_%s.txt", year.Data(), process_had.Data()));
  for(int i=0; i<files_lep.size(); i++) {
    ch_v15_lep->Add(files_lep.at(i));
  }
  for(int i=0; i<files_semi.size(); i++) {
    ch_v15_semi->Add(files_semi.at(i));
  }
  for(int i=0; i<files_had.size(); i++) {
    ch_v15_had->Add(files_had.at(i));
  }
  //===================================


  cout << "[v9] GetEntries: " << ch_v9->GetEntries() << endl;
//  cout << "[v15] GetEntries: " << ch_v15->GetEntries() << endl;

  // histograms
  TH1D *nleps_v9 = new TH1D("nleps_v9" , "nleps;nleps;Events", 5, 0, 5);
  TH1D *njets_v9 = new TH1D("njets_v9" , "njets;njets;Events", 15, 0, 15);
  TH1D *nbm_v9   = new TH1D("nbm_v9"   , "nbm;nbm;Events", 8, 0, 8);
  TH1D *ht_v9    = new TH1D("ht_v9"    , "ht;ht;Events", 40, 0, 4000);
  TH1D *mj12_v9  = new TH1D("mj12_v9"  , "mj12;mj12;Events", 3, 500, 1400);

  // ======================= to add stitch_ht cut =========================
  TH1D *nleps_v9_tt = new TH1D("nleps_v9_tt" , "nleps_v9_tt", 5, 0, 5);
  TH1D *njets_v9_tt = new TH1D("njets_v9_tt" , "njets_v9_tt", 15, 0, 15);
  TH1D *nbm_v9_tt   = new TH1D("nbm_v9_tt"   , "nbm_v9_tt", 8, 0, 8);
  TH1D *ht_v9_tt    = new TH1D("ht_v9_tt"    , "ht_v9_tt", 40, 0, 4000);
  TH1D *mj12_v9_tt  = new TH1D("mj12_v9_tt"  , "mj12_v9_tt", 3, 500, 1400);
  // =====================================================================

  TH1D *nleps_v15_lep = new TH1D("nleps_v15_lep", "nleps_v15_lep", 5, 0, 5);
  TH1D *njets_v15_lep = new TH1D("njets_v15_lep", "njets_v15_lep", 15, 0, 15);
  TH1D *nbm_v15_lep   = new TH1D("nbm_v15_lep"  , "nbm_v15_lep", 8, 0, 8);
  TH1D *ht_v15_lep    = new TH1D("ht_v15_lep"   , "ht_v15_lep", 40, 0, 4000);
  TH1D *mj12_v15_lep  = new TH1D("mj12_v15_lep" , "mj12_v15_lep", 3, 500, 1400);

  TH1D *nleps_v15_semi = new TH1D("nleps_v15_semi", "nleps_v15_semi", 5, 0, 5);
  TH1D *njets_v15_semi = new TH1D("njets_v15_semi", "njets_v15_semi", 15, 0, 15);
  TH1D *nbm_v15_semi   = new TH1D("nbm_v15_semi"  , "nbm_v15_semi", 8, 0, 8);
  TH1D *ht_v15_semi    = new TH1D("ht_v15_semi"   , "ht_v15_semi", 40, 0, 4000);
  TH1D *mj12_v15_semi  = new TH1D("mj12_v15_semi" , "mj12_v15_semi", 3, 500, 1400);

  TH1D *nleps_v15_had = new TH1D("nleps_v15_had", "nleps_v15_had", 5, 0, 5);
  TH1D *njets_v15_had = new TH1D("njets_v15_had", "njets_v15_had", 15, 0, 15);
  TH1D *nbm_v15_had   = new TH1D("nbm_v15_had"  , "nbm_v15_had", 8, 0, 8);
  TH1D *ht_v15_had    = new TH1D("ht_v15_had"   , "ht_v15_had", 40, 0, 4000);
  TH1D *mj12_v15_had  = new TH1D("mj12_v15_had" , "mj12_v15_had", 3, 500, 1400);

/*
  TH1D *nleps_v15 = new TH1D("nleps_v15", "nleps_v15", 5, 0, 5);
  TH1D *njets_v15 = new TH1D("njets_v15", "njets_v15", 15, 0, 15);
  TH1D *nbm_v15   = new TH1D("nbm_v15"  , "nbm_v15", 8, 0, 8);
  TH1D *ht_v15    = new TH1D("ht_v15"   , "ht_v15", 40, 0, 4000);
  TH1D *mj12_v15  = new TH1D("mj12_v15" , "mj12_v15", 3, 500, 1400);
*/



  // fill

  ch_v9->Draw("min(nleps, 4.999)>>nleps_v9"  , "pass*weight", "");
  ch_v9->Draw("min(njets, 14.999)>>njets_v9" , "pass*weight", "");
  ch_v9->Draw("min(nbm, 7.999)>>nbm_v9"      , "pass*weight", "");
  ch_v9->Draw("min(ht, 3999.999)>>ht_v9"     , "pass*weight", "");
  ch_v9->Draw("min(mj12, 1399.999)>>mj12_v9" , "pass*weight", "");

  // =================== to add stitch_ht ===================================
  
  ch_v9_tt->Draw("min(nleps, 4.999)>>nleps_v9_tt"  , "stitch_ht*weight", "");
  ch_v9_tt->Draw("min(njets, 14.999)>>njets_v9_tt" , "stitch_ht*weight", "");
  ch_v9_tt->Draw("min(nbm, 7.999)>>nbm_v9_tt"      , "stitch_ht*weight", "");
  ch_v9_tt->Draw("min(ht, 3999.999)>>ht_v9_tt"     , "stitch_ht*weight", "");
  ch_v9_tt->Draw("min(mj12, 1399.999)>>mj12_v9_tt" , "stitch_ht*weight", "");

  // ==========================================================================

  ch_v15_lep->Draw("min(nleps, 4.999)>>nleps_v15_lep"  , "pass*1000*96.98*gen_weight/37820110815", "");
  ch_v15_lep->Draw("min(njets, 14.999)>>njets_v15_lep" , "pass*1000*96.98*gen_weight/37820110815", "");
  ch_v15_lep->Draw("min(nbm, 7.999)>>nbm_v15_lep"      , "pass*1000*96.98*gen_weight/37820110815", "");
  ch_v15_lep->Draw("min(ht, 3999.999)>>ht_v15_lep"     , "pass*1000*96.98*gen_weight/37820110815", "");
  ch_v15_lep->Draw("min(mj12, 1399.999)>>mj12_v15_lep" , "pass*1000*96.98*gen_weight/37820110815", "");


  ch_v15_semi->Draw("min(nleps, 4.999)>>nleps_v15_semi"  , "pass*1000*404.5*gen_weight/161967471676", "");
  ch_v15_semi->Draw("min(njets, 14.999)>>njets_v15_semi" , "pass*1000*404.5*gen_weight/161967471676", "");
  ch_v15_semi->Draw("min(nbm, 7.999)>>nbm_v15_semi"      , "pass*1000*404.5*gen_weight/161967471676", "");
  ch_v15_semi->Draw("min(ht, 3999.999)>>ht_v15_semi"     , "pass*1000*404.5*gen_weight/161967471676", "");
  ch_v15_semi->Draw("min(mj12, 1399.999)>>mj12_v15_semi" , "pass*1000*404.5*gen_weight/161967471676", "");

  ch_v15_had->Draw("min(nleps, 4.999)>>nleps_v15_had"  , "pass*1000*422.1*gen_weight/164126807674", "");
  ch_v15_had->Draw("min(njets, 14.999)>>njets_v15_had" , "pass*1000*422.1*gen_weight/164126807674", "");
  ch_v15_had->Draw("min(nbm, 7.999)>>nbm_v15_had"      , "pass*1000*422.1*gen_weight/164126807674", "");
  ch_v15_had->Draw("min(ht, 3999.999)>>ht_v15_had"     , "pass*1000*422.1*gen_weight/164126807674", "");
  ch_v15_had->Draw("min(mj12, 1399.999)>>mj12_v15_had" , "pass*1000*422.1*gen_weight/164126807674", "");

/*
  ch_v9->Draw("min(nleps, 4.999)>>nleps_v9"  , "pass", "");
  ch_v9->Draw("min(njets, 14.999)>>njets_v9" , "pass", "");
  ch_v9->Draw("min(nbm, 7.999)>>nbm_v9"      , "pass", "");
  ch_v9->Draw("min(ht, 3999.999)>>ht_v9"     , "pass", "");
  ch_v9->Draw("min(mj12, 1399.999)>>mj12_v9" , "pass", "");

  ch_v15_lep->Draw("min(nleps, 4.999)>>nleps_v15_lep"  , "pass", "");
  ch_v15_lep->Draw("min(njets, 14.999)>>njets_v15_lep" , "pass", "");
  ch_v15_lep->Draw("min(nbm, 7.999)>>nbm_v15_lep"      , "pass", "");
  ch_v15_lep->Draw("min(ht, 3999.999)>>ht_v15_lep"     , "pass", "");
  ch_v15_lep->Draw("min(mj12, 1399.999)>>mj12_v15_lep" , "pass", "");


  ch_v15_semi->Draw("min(nleps, 4.999)>>nleps_v15_semi"  , "pass", "");
  ch_v15_semi->Draw("min(njets, 14.999)>>njets_v15_semi" , "pass", "");
  ch_v15_semi->Draw("min(nbm, 7.999)>>nbm_v15_semi"      , "pass", "");
  ch_v15_semi->Draw("min(ht, 3999.999)>>ht_v15_semi"     , "pass", "");
  ch_v15_semi->Draw("min(mj12, 1399.999)>>mj12_v15_semi" , "pass", "");

  ch_v15_had->Draw("min(nleps, 4.999)>>nleps_v15_had"  , "pass", "");
  ch_v15_had->Draw("min(njets, 14.999)>>njets_v15_had" , "pass", "");
  ch_v15_had->Draw("min(nbm, 7.999)>>nbm_v15_had"      , "pass", "");
  ch_v15_had->Draw("min(ht, 3999.999)>>ht_v15_had"     , "pass", "");
  ch_v15_had->Draw("min(mj12, 1399.999)>>mj12_v15_had" , "pass", "");
*/

/*
  ch_v15->Draw("min(nleps, 4.999)>>nleps_v15"  , "pass", "");
  ch_v15->Draw("min(njets, 14.999)>>njets_v15" , "pass", "");
  ch_v15->Draw("min(nbm, 7.999)>>nbm_v15"      , "pass", "");
  ch_v15->Draw("min(ht, 3999.999)>>ht_v15"     , "pass", "");
  ch_v15->Draw("min(mj12, 1399.999)>>mj12_v15" , "pass", "");
*/

  // clone
/*
  TH1D *nleps_v9_clone = (TH1D*)nleps_v9->Clone();
  TH1D *njets_v9_clone = (TH1D*)njets_v9->Clone();
  TH1D *nbm_v9_clone   = (TH1D*)nbm_v9->Clone();
  TH1D *ht_v9_clone    = (TH1D*)ht_v9->Clone();
  TH1D *mj12_v9_clone  = (TH1D*)mj12_v9->Clone();

  TH1D *nleps_v15_clone = (TH1D*)nleps_v15_lep->Clone();
  TH1D *njets_v15_clone = (TH1D*)njets_v15_lep->Clone();
  TH1D *nbm_v15_clone   = (TH1D*)nbm_v15_lep->Clone();
  TH1D *ht_v15_clone    = (TH1D*)ht_v15_lep->Clone();
  TH1D *mj12_v15_clone  = (TH1D*)mj12_v15_lep->Clone();

  TH1D *nleps_v15_clone2 = (TH1D*)nleps_v15_lep->Clone();
  TH1D *njets_v15_clone2 = (TH1D*)njets_v15_lep->Clone();
  TH1D *nbm_v15_clone2   = (TH1D*)nbm_v15_lep->Clone();
  TH1D *ht_v15_clone2    = (TH1D*)ht_v15_lep->Clone();
  TH1D *mj12_v15_clone2  = (TH1D*)mj12_v15_lep->Clone();
*/

  // BJ's comment
  TH1D *nleps_v9_clone = (TH1D*)nleps_v9->Clone("nleps_v9_clone");
  TH1D *njets_v9_clone = (TH1D*)njets_v9->Clone("njets_v9_clone");
  TH1D *nbm_v9_clone   = (TH1D*)nbm_v9->Clone("nbm_v9_clone");
  TH1D *ht_v9_clone    = (TH1D*)ht_v9->Clone("ht_v9_clone");
  TH1D *mj12_v9_clone  = (TH1D*)mj12_v9->Clone("mj12_v9_clone");

  TH1D *nleps_v15_clone = (TH1D*)nleps_v15_lep->Clone("nleps_v15_clone");
  TH1D *njets_v15_clone = (TH1D*)njets_v15_lep->Clone("njets_v15_clone");
  TH1D *nbm_v15_clone   = (TH1D*)nbm_v15_lep->Clone("nbm_v15_clone");
  TH1D *ht_v15_clone    = (TH1D*)ht_v15_lep->Clone("ht_v15_clone");
  TH1D *mj12_v15_clone  = (TH1D*)mj12_v15_lep->Clone("mj12_v15_clone");

  TH1D *nleps_v15_clone2 = (TH1D*)nleps_v15_lep->Clone("nleps_v15_clone2");
  TH1D *njets_v15_clone2 = (TH1D*)njets_v15_lep->Clone("njets_v15_clone2");
  TH1D *nbm_v15_clone2   = (TH1D*)nbm_v15_lep->Clone("nbm_v15_clone2");
  TH1D *ht_v15_clone2    = (TH1D*)ht_v15_lep->Clone("ht_v15_clone2");
  TH1D *mj12_v15_clone2  = (TH1D*)mj12_v15_lep->Clone("mj12_v15_clone2");


  // ======= to Add TTjets stitch cut ============================
  
  nleps_v9_clone->Add(nleps_v9_tt, 1);
  njets_v9_clone->Add(njets_v9_tt, 1);
  nbm_v9_clone->Add(nbm_v9_tt, 1);
  ht_v9_clone->Add(ht_v9_tt, 1);
  mj12_v9_clone->Add(mj12_v9_tt, 1);
  
  // =========================================================

  nleps_v15_clone->Add(nleps_v15_semi, 1); nleps_v15_clone->Add(nleps_v15_had, 1);
  njets_v15_clone->Add(njets_v15_semi, 1); njets_v15_clone->Add(njets_v15_had, 1);
  nbm_v15_clone->Add(nbm_v15_semi, 1); nbm_v15_clone->Add(nbm_v15_had, 1);
  ht_v15_clone->Add(ht_v15_semi, 1); ht_v15_clone->Add(ht_v15_had, 1);
  mj12_v15_clone->Add(mj12_v15_semi, 1); mj12_v15_clone->Add(mj12_v15_had, 1);


  nleps_v15_clone2->Add(nleps_v15_semi, 1); nleps_v15_clone2->Add(nleps_v15_had, 1);
  njets_v15_clone2->Add(njets_v15_semi, 1); njets_v15_clone2->Add(njets_v15_had, 1);
  nbm_v15_clone2->Add(nbm_v15_semi, 1); nbm_v15_clone2->Add(nbm_v15_had, 1);
  ht_v15_clone2->Add(ht_v15_semi, 1); ht_v15_clone2->Add(ht_v15_had, 1);
  mj12_v15_clone2->Add(mj12_v15_semi, 1); mj12_v15_clone2->Add(mj12_v15_had, 1);


  auto setup_hist = [](TH1D* h_ratio, TString ytitle){
    h_ratio->SetStats(0);
    h_ratio->SetTitle("");
    h_ratio->GetXaxis()->SetLabelSize(0.1);
    h_ratio->GetXaxis()->SetLabelOffset(0.025);
    h_ratio->GetXaxis()->SetTitleOffset(1.2);
    h_ratio->GetXaxis()->SetTitleSize(0.1);
    h_ratio->GetYaxis()->SetRangeUser(0.1,1.9);
    h_ratio->GetYaxis()->SetNdivisions(505);
    h_ratio->GetYaxis()->SetLabelSize(0.08);
    h_ratio->GetYaxis()->SetTitle(ytitle);
    h_ratio->GetYaxis()->SetTitleSize(0.1);
    h_ratio->GetYaxis()->SetTitleOffset(0.4);
  };

  setup_hist(nleps_v15_clone, "v15 / v9");
  setup_hist(njets_v15_clone, "v15 / v9");
  setup_hist(nbm_v15_clone,   "v15 / v9");
  setup_hist(ht_v15_clone,    "v15 / v9");
  setup_hist(mj12_v15_clone,  "v15 / v9");

  // canvas
  TCanvas *c = new TCanvas("c", "c", 3600, 2400);
  c->Divide(3,2);
  TPad *tpad, *bpad;
  TLine *line;

  // draw function
  auto draw_comp = [&](int pad, TH1D* h_v15, TH1D* h_v9, TH1D* h_ratio, TString xtitle, double xmin, double xmax){
    c->cd(pad);
    tpad = new TPad("tpad","tpad", 0., 0.3, 1., 1.);
    tpad->SetBottomMargin(0.04); tpad->Draw(); tpad->cd();
    gPad->SetLogy();
    h_v15->SetLineColor(kRed);
    h_v9->SetLineColor(kBlue);
    h_v15->GetYaxis()->SetTitle("Events");
    h_v15->Draw("hist");
//    h_v9->Scale(1.*h_v15->Integral()/h_v9->Integral());
    h_v9->Draw("same hist");
    TLegend *leg = new TLegend(0.15, 0.1, 0.48, 0.25);
    //leg->AddEntry(h_v15, Form("MC_v15 [%lld]", ch_v15->GetEntries()));
    leg->AddEntry(h_v15, Form("MC_v15 [%lld]", ch_v15_lep->GetEntries()+ch_v15_semi->GetEntries()+ch_v15_had->GetEntries()));
    leg->AddEntry(h_v9 , Form("MC_v9 [%lld]", ch_v9->GetEntries()));
    leg->SetTextSize(0.04);
    leg->Draw();

    c->cd(pad);
    bpad = new TPad("bpad","bpad", 0., 0., 1., 0.305);
    bpad->SetTopMargin(0.); bpad->SetBottomMargin(0.3); bpad->SetFillStyle(4000);
    bpad->Draw(); bpad->cd();
    h_v15->SetLineColor(kRed);
    h_ratio->Divide(h_v9);
    h_ratio->SetMarkerStyle(20);
    h_ratio->GetXaxis()->SetTitle(xtitle);
    h_ratio->Draw("hist ex0 p");
    line = new TLine(xmin, 1., xmax, 1.);
    line->SetLineColor(1); line->SetLineWidth(1); line->SetLineStyle(2);
    line->Draw("same");
  };

  draw_comp(1, nleps_v15_clone2, nleps_v9_clone, nleps_v15_clone, "nlep", 0, 5);
  draw_comp(2, njets_v15_clone2, njets_v9_clone, njets_v15_clone, "njet", 0, 15);
  draw_comp(3, nbm_v15_clone2,   nbm_v9_clone,   nbm_v15_clone,   "nbm", 0, 8);
  draw_comp(4, ht_v15_clone2,    ht_v9_clone,    ht_v15_clone,    "ht", 0, 4000);
  draw_comp(5, mj12_v15_clone2,  mj12_v9_clone,  mj12_v15_clone,  "mj12", 500, 1400);

  c->Print("/data3/gen_rpv/valid_v15v9/"+year+"/"+process+"_"+year+"_weight_HT_stitch"+".png");
//  c->Print("/data3/gen_rpv/valid_v15v9/"+year+"/"+process+"_"+year+".pdf");
}

int main(int argc, char **argv)
{
  TString year, mass;
  year = argv[1];
  mass = argv[2];

  valid_v9v15_processed_bkg(year, mass);

  return 0;
}

