// g++ -std=c++17 -O2 -o valid_v9v15_skimmed_tt_module valid_v9v15_skimmed_tt_module.cpp $(root-config --cflags --libs)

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
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include <TSystem.h>

// JEC
#include "JetCorrectorParameters.h"
#include "JetCorrectionUncertainty.h"
#include "FactorizedJetCorrector.h"

// btag
#include "BTagCalibrationStandalone.h"

#include "lepTools.h"
#include "inJSON.h"
#include "utilities.h"

using namespace std;

// Function prototype declaration
void draw_comparison_plot(TCanvas* c, int pad_number, TH1D* h_v15, TH1D* h_v9, TH1D* h_ratio,
                          TString xtitle, double xmin, double xmax, int n_divisions, TLegend* legend,
                          double ymin = 0, double ymax = 0);

// Main analysis and plotting function
void valid_v9v15_skimmed_tt_module(TString year, TString mass)
{
  TH1::SetDefaultSumw2();
  gStyle->SetOptStat(0);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);

  TString process = Form("TT_TuneCP5_13p6TeV_powheg-pythia8");
  TString process_lep = Form("TTto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8");
  TString process_semi = Form("TTtoLNu2Q_TuneCP5_13p6TeV_powheg-pythia8");
  TString process_had = Form("TTto4Q_TuneCP5_13p6TeV_powheg-pythia8");

  // Data loading (TChain setup)
  TChain* ch_v9 = new TChain("tree");
  TChain* ch_v9_tt = new TChain("tree");
  TChain* ch_v15_lep = new TChain("tree");
  TChain* ch_v15_semi = new TChain("tree");
  TChain* ch_v15_had = new TChain("tree");

  ch_v9_tt->Add("/data3/nanoprocessing/skimmed_241201/UL2018/TTJets_TuneCP5_13TeV-madgraphMLM-pythia8/*.root");
  ch_v9->Add("/data3/nanoprocessing/skimmed_241201/UL2018/TTJets_HT-600to800_TuneCP5_13TeV-madgraphMLM-pythia8/*.root");
  ch_v9->Add("/data3/nanoprocessing/skimmed_241201/UL2018/TTJets_HT-800to1200_TuneCP5_13TeV-madgraphMLM-pythia8/*.root");
  ch_v9->Add("/data3/nanoprocessing/skimmed_241201/UL2018/TTJets_HT-1200to2500_TuneCP5_13TeV-madgraphMLM-pythia8/*.root");
  ch_v9->Add("/data3/nanoprocessing/skimmed_241201/UL2018/TTJets_HT-2500toInf_TuneCP5_13TeV-madgraphMLM-pythia8/*.root");
  ch_v15_lep->Add("/data3/trigeff_test/skimmed_250922_trigeff_mc/2024/TTto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8/*.root");
  ch_v15_semi->Add("/data3/trigeff_test/skimmed_250922_trigeff_mc/2024/TbarWplustoLNu2Q_TuneCP5_13p6TeV_powheg-pythia8/*.root");
  ch_v15_had->Add("/data3/trigeff_test/skimmed_250922_trigeff_mc/2024/TTto4Q_TuneCP5_13p6TeV_powheg-pythia8/*.root");

  cout << "[v9] GetEntries: " << ch_v9->GetEntries() << endl;

  // Create histograms
  TH1D* nleps_v9 = new TH1D("nleps_v9", "", 5, 0, 5);
  TH1D* njets_v9 = new TH1D("njets_v9", "", 11, 4, 15);
  TH1D* nbm_v9   = new TH1D("nbm_v9", "", 8, 0, 8);
  TH1D* ht_v9    = new TH1D("ht_v9", "", 20, 1200, 5000);
  TH1D* mj12_v9  = new TH1D("mj12_v9", "", 20, 500, 2500);

  TH1D* nleps_v9_tt = new TH1D("nleps_v9_tt", "", 5, 0, 5);
  TH1D* njets_v9_tt = new TH1D("njets_v9_tt", "", 11, 4, 15);
  TH1D* nbm_v9_tt   = new TH1D("nbm_v9_tt", "", 8, 0, 8);
  TH1D* ht_v9_tt    = new TH1D("ht_v9_tt", "", 20, 1200, 5000);
  TH1D* mj12_v9_tt  = new TH1D("mj12_v9_tt", "", 20, 500, 2500);

  TH1D* nleps_v15_lep = new TH1D("nleps_v15_lep", "", 5, 0, 5);
  TH1D* njets_v15_lep = new TH1D("njets_v15_lep", "", 11, 4, 15);
  TH1D* nbm_v15_lep   = new TH1D("nbm_v15_lep", "", 8, 0, 8);
  TH1D* ht_v15_lep    = new TH1D("ht_v15_lep", "", 20, 1200, 5000);
  TH1D* mj12_v15_lep  = new TH1D("mj12_v15_lep", "", 20, 500, 2500);

  TH1D* nleps_v15_semi = new TH1D("nleps_v15_semi", "", 5, 0, 5);
  TH1D* njets_v15_semi = new TH1D("njets_v15_semi", "", 11, 4, 15);
  TH1D* nbm_v15_semi   = new TH1D("nbm_v15_semi", "", 8, 0, 8);
  TH1D* ht_v15_semi    = new TH1D("ht_v15_semi", "", 20, 1200, 5000);
  TH1D* mj12_v15_semi  = new TH1D("mj12_v15_semi", "", 20, 500, 2500);

  TH1D* nleps_v15_had = new TH1D("nleps_v15_had", "", 5, 0, 5);
  TH1D* njets_v15_had = new TH1D("njets_v15_had", "", 11, 4, 15);
  TH1D* nbm_v15_had   = new TH1D("nbm_v15_had", "", 8, 0, 8);
  TH1D* ht_v15_had    = new TH1D("ht_v15_had", "", 20, 1200, 5000);
  TH1D* mj12_v15_had  = new TH1D("mj12_v15_had", "", 20, 500, 2500);

  // Fill histograms
  ch_v9->Draw("min(nleps, 4.999)>>nleps_v9", "pass*w_lumi", "goff");
  ch_v9->Draw("min(njets, 14.999)>>njets_v9", "pass*w_lumi", "goff");
  ch_v9->Draw("min(nbm, 7.999)>>nbm_v9", "pass*w_lumi", "goff");
  ch_v9->Draw("min(ht, 4999.999)>>ht_v9", "pass*w_lumi", "goff");
  ch_v9->Draw("min(mj12, 2499.999)>>mj12_v9", "pass*w_lumi", "goff");

  ch_v9_tt->Draw("min(nleps, 4.999)>>nleps_v9_tt", "stitch_ht*w_lumi", "goff");
  ch_v9_tt->Draw("min(njets, 14.999)>>njets_v9_tt", "stitch_ht*w_lumi", "goff");
  ch_v9_tt->Draw("min(nbm, 7.999)>>nbm_v9_tt", "stitch_ht*w_lumi", "goff");
  ch_v9_tt->Draw("min(ht, 4999.999)>>ht_v9_tt", "stitch_ht*w_lumi", "goff");
  ch_v9_tt->Draw("min(mj12, 2499.999)>>mj12_v9_tt", "stitch_ht*w_lumi", "goff");

  ch_v15_lep->Draw("min(nleps, 4.999)>>nleps_v15_lep", "pass*1000*96.98*gen_weight/37820110815", "goff");
  ch_v15_lep->Draw("min(njets, 14.999)>>njets_v15_lep", "pass*1000*96.98*gen_weight/37820110815", "goff");
  ch_v15_lep->Draw("min(nbm, 7.999)>>nbm_v15_lep", "pass*1000*96.98*gen_weight/37820110815", "goff");
  ch_v15_lep->Draw("min(ht, 4999.999)>>ht_v15_lep", "pass*1000*96.98*gen_weight/37820110815", "goff");
  ch_v15_lep->Draw("min(mj12, 2499.999)>>mj12_v15_lep", "pass*1000*96.98*gen_weight/37820110815", "goff");

  ch_v15_semi->Draw("min(nleps, 4.999)>>nleps_v15_semi", "pass*1000*404.5*gen_weight/161967471676", "goff");
  ch_v15_semi->Draw("min(njets, 14.999)>>njets_v15_semi", "pass*1000*404.5*gen_weight/161967471676", "goff");
  ch_v15_semi->Draw("min(nbm, 7.999)>>nbm_v15_semi", "pass*1000*404.5*gen_weight/161967471676", "goff");
  ch_v15_semi->Draw("min(ht, 4999.999)>>ht_v15_semi", "pass*1000*404.5*gen_weight/161967471676", "goff");
  ch_v15_semi->Draw("min(mj12, 2499.999)>>mj12_v15_semi", "pass*1000*404.5*gen_weight/161967471676", "goff");

  ch_v15_had->Draw("min(nleps, 4.999)>>nleps_v15_had", "pass*1000*422.1*gen_weight/164126807674", "goff");
  ch_v15_had->Draw("min(njets, 14.999)>>njets_v15_had", "pass*1000*422.1*gen_weight/164126807674", "goff");
  ch_v15_had->Draw("min(nbm, 7.999)>>nbm_v15_had", "pass*1000*422.1*gen_weight/164126807674", "goff");
  ch_v15_had->Draw("min(ht, 4999.999)>>ht_v15_had", "pass*1000*422.1*gen_weight/164126807674", "goff");
  ch_v15_had->Draw("min(mj12, 2499.999)>>mj12_v15_had", "pass*1000*422.1*gen_weight/164126807674", "goff");

  // Combine histograms from different samples
  TH1D* nleps_v9_total = (TH1D*)nleps_v9->Clone("nleps_v9_total");
  nleps_v9_total->Add(nleps_v9_tt);
  TH1D* njets_v9_total = (TH1D*)njets_v9->Clone("njets_v9_total");
  njets_v9_total->Add(njets_v9_tt);
  TH1D* nbm_v9_total = (TH1D*)nbm_v9->Clone("nbm_v9_total");
  nbm_v9_total->Add(nbm_v9_tt);
  TH1D* ht_v9_total = (TH1D*)ht_v9->Clone("ht_v9_total");
  ht_v9_total->Add(ht_v9_tt);
  TH1D* mj12_v9_total = (TH1D*)mj12_v9->Clone("mj12_v9_total");
  mj12_v9_total->Add(mj12_v9_tt);

  TH1D* nleps_v15_total = (TH1D*)nleps_v15_lep->Clone("nleps_v15_total");
  nleps_v15_total->Add(nleps_v15_semi); nleps_v15_total->Add(nleps_v15_had);
  TH1D* njets_v15_total = (TH1D*)njets_v15_lep->Clone("njets_v15_total");
  njets_v15_total->Add(njets_v15_semi); njets_v15_total->Add(njets_v15_had);
  TH1D* nbm_v15_total = (TH1D*)nbm_v15_lep->Clone("nbm_v15_total");
  nbm_v15_total->Add(nbm_v15_semi); nbm_v15_total->Add(nbm_v15_had);
  TH1D* ht_v15_total = (TH1D*)ht_v15_lep->Clone("ht_v15_total");
  ht_v15_total->Add(ht_v15_semi); ht_v15_total->Add(ht_v15_had);
  TH1D* mj12_v15_total = (TH1D*)mj12_v15_lep->Clone("mj12_v15_total");
  mj12_v15_total->Add(mj12_v15_semi); mj12_v15_total->Add(mj12_v15_had);

  // Clone histograms for ratio plots
  TH1D* h_ratio_nleps = (TH1D*)nleps_v15_total->Clone("h_ratio_nleps");
  TH1D* h_ratio_njets = (TH1D*)njets_v15_total->Clone("h_ratio_njets");
  TH1D* h_ratio_nbm = (TH1D*)nbm_v15_total->Clone("h_ratio_nbm");
  TH1D* h_ratio_ht = (TH1D*)ht_v15_total->Clone("h_ratio_ht");
  TH1D* h_ratio_mj12 = (TH1D*)mj12_v15_total->Clone("h_ratio_mj12");

  // Create canvas and legends
  TCanvas* c = new TCanvas("c", "c", 1800, 1200);
  c->Divide(3,2);

  TLegend* leg_default = new TLegend(0.60, 0.73, 0.88, 0.85);
  leg_default->SetFillStyle(0);
  leg_default->SetBorderSize(0);
  leg_default->AddEntry(nleps_v15_total, "2024 (v15)", "l");
  leg_default->AddEntry(nleps_v9_total, "UL2018 (v9)", "l");
  leg_default->SetTextSize(0.06);

  // Draw plots
  draw_comparison_plot(c, 1, nleps_v15_total, nleps_v9_total, h_ratio_nleps, "nlep", 0, 5, 5, leg_default);
  draw_comparison_plot(c, 2, njets_v15_total, njets_v9_total, h_ratio_njets, "njet", 4, 15, 11, leg_default);
  draw_comparison_plot(c, 3, nbm_v15_total,   nbm_v9_total,   h_ratio_nbm,   "nbm", 0, 8, 8, leg_default);
  draw_comparison_plot(c, 4, ht_v15_total,    ht_v9_total,    h_ratio_ht,    "H_{T} [GeV]", 1200, 5000, 505, leg_default);
  draw_comparison_plot(c, 5, mj12_v15_total,  mj12_v9_total,  h_ratio_mj12,  "M_{J} [GeV]", 500, 2500, 4, leg_default);

  c->Print("/data3/gen_rpv/valid_v15v9/"+year+"/"+process+"_"+year+"_w_lumi_HT_stitch_skimmed"+".png");
}

// Modularized function for drawing plots
void draw_comparison_plot(TCanvas* c, int pad_number, TH1D* h_v15, TH1D* h_v9, TH1D* h_ratio,
                          TString xtitle, double xmin, double xmax, int n_divisions, TLegend* legend,
                          double ymin, double ymax)
{
  c->cd(pad_number);

  // Top pad
  TPad* tpad = new TPad("tpad", "tpad", 0., 0.3, 1., 1.);
  tpad->SetLeftMargin(0.15);
  tpad->SetRightMargin(0.05);
  tpad->SetTopMargin(0.08);
  tpad->SetBottomMargin(0.02);
  tpad->Draw();
  tpad->cd();
  gPad->SetLogy();

  h_v15->SetStats(0);
  h_v15->SetTitle("");
  h_v9->SetStats(0);
  h_v15->SetLineColor(kRed);
  h_v9->SetLineColor(kBlue);

  h_v15->GetYaxis()->SetTitle("Events");
  h_v15->GetYaxis()->SetTitleSize(0.06);
  h_v15->GetYaxis()->SetTitleOffset(1.2);
  h_v15->GetXaxis()->SetLabelSize(0);
  h_v15->GetXaxis()->SetNdivisions(n_divisions);

  if (ymax > ymin) { // Apply only if Y-axis range is specified
    h_v15->GetYaxis()->SetRangeUser(ymin, ymax);
  }

  h_v15->Draw("hist");
  h_v9->Draw("same hist");

  TLatex* latex = new TLatex();
  latex->SetTextSize(0.05);
  latex->DrawLatexNDC(0.18, 0.93, "CMS #font[52]{Preliminary}");

  legend->Draw();

  c->cd(pad_number);

  // Bottom ratio pad
  TPad* bpad = new TPad("bpad", "bpad", 0., 0., 1., 0.305);
  bpad->SetLeftMargin(0.15);
  bpad->SetRightMargin(0.05);
  bpad->SetTopMargin(0.0);
  bpad->SetBottomMargin(0.35);
  bpad->Draw();
  bpad->cd();

  h_ratio->Divide(h_v9);
  h_ratio->SetStats(0);
  h_ratio->SetTitle("");
  h_ratio->SetMarkerStyle(20);

  h_ratio->GetXaxis()->SetTitle(xtitle);
  h_ratio->GetXaxis()->SetLabelSize(0.12);
  h_ratio->GetXaxis()->SetTitleSize(0.14);
  h_ratio->GetXaxis()->SetTitleOffset(1.0);
  h_ratio->GetXaxis()->SetNdivisions(n_divisions);

  h_ratio->GetYaxis()->SetTitle("v15 / v9");
  h_ratio->GetYaxis()->SetRangeUser(0.1, 1.9);
  h_ratio->GetYaxis()->SetNdivisions(505);
  h_ratio->GetYaxis()->SetLabelSize(0.1);
  h_ratio->GetYaxis()->SetTitleSize(0.12);
  h_ratio->GetYaxis()->SetTitleOffset(0.45);
  
  h_ratio->Draw("ep");

  TLine* line = new TLine(xmin, 1., xmax, 1.);
  line->SetLineColor(kBlack);
  line->SetLineWidth(1);
  line->SetLineStyle(2);
  line->Draw("same");
}


int main(int argc, char **argv)
{
  TString year, mass;
  year = argv[1];
  mass = argv[2];

  valid_v9v15_skimmed_tt_module(year, mass);

  return 0;
}
