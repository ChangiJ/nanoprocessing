// g++ -std=c++17 -O2 -o valid_v9v15_skimmed_tt_complete valid_v9v15_skimmed_tt_complete.cpp $(root-config --cflags --libs)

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
void valid_v9v15_skimmed_tt_complete(TString year, TString mass)
{
  TH1::SetDefaultSumw2();
  gStyle->SetOptStat(0);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);

  TString process = Form("TT_TuneCP5_13p6TeV_powheg-pythia8");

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
  ch_v15_semi->Add("/data3/trigeff_test/skimmed_250922_trigeff_mc/2024/TTtoLNu2Q_TuneCP5_13p6TeV_powheg-pythia8/*.root");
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
  ch_v9->Draw("min(nleps, 4.999)>>nleps_v9", "pass*300*w_lumi", "goff");
  ch_v9->Draw("min(njets, 14.999)>>njets_v9", "pass*300*w_lumi", "goff");
  ch_v9->Draw("min(nbm, 7.999)>>nbm_v9", "pass*300*w_lumi", "goff");
  ch_v9->Draw("min(ht, 4999.999)>>ht_v9", "pass*300*w_lumi", "goff");
  ch_v9->Draw("min(mj12, 2499.999)>>mj12_v9", "pass*300*w_lumi", "goff");

  ch_v9_tt->Draw("min(nleps, 4.999)>>nleps_v9_tt", "stitch_ht*300*w_lumi", "goff");
  ch_v9_tt->Draw("min(njets, 14.999)>>njets_v9_tt", "stitch_ht*300*w_lumi", "goff");
  ch_v9_tt->Draw("min(nbm, 7.999)>>nbm_v9_tt", "stitch_ht*300*w_lumi", "goff");
  ch_v9_tt->Draw("min(ht, 4999.999)>>ht_v9_tt", "stitch_ht*300*w_lumi", "goff");
  ch_v9_tt->Draw("min(mj12, 2499.999)>>mj12_v9_tt", "stitch_ht*300*w_lumi", "goff");

  ch_v15_lep->Draw("min(nleps, 4.999)>>nleps_v15_lep", "pass*300*1000*96.98*gen_weight/37820110815", "goff");
  ch_v15_lep->Draw("min(njets, 14.999)>>njets_v15_lep", "pass*300*1000*96.98*gen_weight/37820110815", "goff");
  ch_v15_lep->Draw("min(nbm, 7.999)>>nbm_v15_lep", "pass*300*1000*96.98*gen_weight/37820110815", "goff");
  ch_v15_lep->Draw("min(ht, 4999.999)>>ht_v15_lep", "pass*300*1000*96.98*gen_weight/37820110815", "goff");
  ch_v15_lep->Draw("min(mj12, 2499.999)>>mj12_v15_lep", "pass*300*1000*96.98*gen_weight/37820110815", "goff");

  ch_v15_semi->Draw("min(nleps, 4.999)>>nleps_v15_semi", "pass*300*1000*404.5*gen_weight/161967471676", "goff");
  ch_v15_semi->Draw("min(njets, 14.999)>>njets_v15_semi", "pass*300*1000*404.5*gen_weight/161967471676", "goff");
  ch_v15_semi->Draw("min(nbm, 7.999)>>nbm_v15_semi", "pass*300*1000*404.5*gen_weight/161967471676", "goff");
  ch_v15_semi->Draw("min(ht, 4999.999)>>ht_v15_semi", "pass*300*1000*404.5*gen_weight/161967471676", "goff");
  ch_v15_semi->Draw("min(mj12, 2499.999)>>mj12_v15_semi", "pass*300*1000*404.5*gen_weight/161967471676", "goff");

  ch_v15_had->Draw("min(nleps, 4.999)>>nleps_v15_had", "pass*300*1000*422.1*gen_weight/164126807674", "goff");
  ch_v15_had->Draw("min(njets, 14.999)>>njets_v15_had", "pass*300*1000*422.1*gen_weight/164126807674", "goff");
  ch_v15_had->Draw("min(nbm, 7.999)>>nbm_v15_had", "pass*300*1000*422.1*gen_weight/164126807674", "goff");
  ch_v15_had->Draw("min(ht, 4999.999)>>ht_v15_had", "pass*300*1000*422.1*gen_weight/164126807674", "goff");
  ch_v15_had->Draw("min(mj12, 2499.999)>>mj12_v15_had", "pass*300*1000*422.1*gen_weight/164126807674", "goff");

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

  // Calculate ratios
  TH1D* h_ratio_nleps = (TH1D*)nleps_v15_total->Clone("h_ratio_nleps");
  h_ratio_nleps->Divide(nleps_v9_total);
  TH1D* h_ratio_njets = (TH1D*)njets_v15_total->Clone("h_ratio_njets");
  h_ratio_njets->Divide(njets_v9_total);
  TH1D* h_ratio_nbm = (TH1D*)nbm_v15_total->Clone("h_ratio_nbm");
  h_ratio_nbm->Divide(nbm_v9_total);
  TH1D* h_ratio_ht = (TH1D*)ht_v15_total->Clone("h_ratio_ht");
  h_ratio_ht->Divide(ht_v9_total);
  TH1D* h_ratio_mj12 = (TH1D*)mj12_v15_total->Clone("h_ratio_mj12");
  h_ratio_mj12->Divide(mj12_v9_total);

  // Create directory and define filenames
  TString output_dir = Form("/data3/gen_rpv/valid_v15v9/%s/%s", year.Data(), process.Data());
  gSystem->mkdir(output_dir, kTRUE);
  TString base_filename = Form("%s/%s_%s_w_lumi_HT_stitch_skimmed", output_dir.Data(), process.Data(), year.Data());

  // Create legend
  TLegend* leg = new TLegend(0.63, 0.75, 0.91, 0.87);
  leg->SetFillStyle(0);
  leg->SetBorderSize(0);
  leg->AddEntry(nleps_v15_total, "2024 (v15)", "l");
  leg->AddEntry(nleps_v9_total, "UL2018 (v9)", "l");
  leg->SetTextSize(0.06);
  leg->SetTextFont(62);

  // --- Create and save individual plots ---
  TString var_names[5] = {"nleps", "njet", "nbm", "ht", "mj"};
  TH1D* hist_v15[5] = {nleps_v15_total, njets_v15_total, nbm_v15_total, ht_v15_total, mj12_v15_total};
  TH1D* hist_v9[5] = {nleps_v9_total, njets_v9_total, nbm_v9_total, ht_v9_total, mj12_v9_total};
  TH1D* hist_ratio[5] = {h_ratio_nleps, h_ratio_njets, h_ratio_nbm, h_ratio_ht, h_ratio_mj12};
  TString xtitles[5] = {"N_{lep}", "N_{jet}", "N_{b}", "H_{T} [GeV]", "M_{J} [GeV]"};
  double xmins[5] = {0, 4, 0, 1200, 500};
  double xmaxs[5] = {5, 15, 8, 5000, 2500};
  int ndivs[5] = {5, 11, 8, 505, 4};

  for (int i=0; i<5; ++i) {
    TCanvas* c_single = new TCanvas(Form("c_single_%s", var_names[i].Data()), "", 800, 800);
    draw_comparison_plot(c_single, 1, hist_v15[i], hist_v9[i], hist_ratio[i], xtitles[i], xmins[i], xmaxs[i], ndivs[i], leg);
    c_single->Print(base_filename + "_" + var_names[i] + ".pdf");
    c_single->Print(base_filename + "_" + var_names[i] + ".png");
    delete c_single;
  }

  // --- Create and save combined plot ---
  TCanvas* c_combined = new TCanvas("c_combined", "c_combined", 1800, 1200);
  c_combined->Divide(3,2);

  draw_comparison_plot(c_combined, 1, nleps_v15_total, nleps_v9_total, h_ratio_nleps, "N_{lep}", 0, 5, 5, leg);
  draw_comparison_plot(c_combined, 2, njets_v15_total, njets_v9_total, h_ratio_njets, "N_{jet}", 4, 15, 11, leg);
  draw_comparison_plot(c_combined, 3, nbm_v15_total,   nbm_v9_total,   h_ratio_nbm,   "N_{b}", 0, 8, 8, leg);
  draw_comparison_plot(c_combined, 4, ht_v15_total,    ht_v9_total,    h_ratio_ht,    "H_{T} [GeV]", 1200, 5000, 505, leg);
  draw_comparison_plot(c_combined, 5, mj12_v15_total,  mj12_v9_total,  h_ratio_mj12,  "M_{J} [GeV]", 500, 2500, 4, leg);

  c_combined->Print(base_filename + ".pdf");
  c_combined->Print(base_filename + ".png");

  delete c_combined;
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

  // Bottom ratio pad
  TPad* bpad = new TPad("bpad", "bpad", 0., 0., 1., 0.3);
  bpad->SetLeftMargin(0.15);
  bpad->SetRightMargin(0.05);
  bpad->SetTopMargin(0.0);
  bpad->SetBottomMargin(0.35);
  bpad->Draw();

  // Draw in top pad
  tpad->cd();
  gPad->SetLogy();

  h_v15->SetStats(0);
  h_v15->SetTitle("");
  h_v9->SetStats(0);
  h_v15->SetLineColor(kRed);
  h_v15->SetLineWidth(2);
  h_v9->SetLineColor(kBlue);
  h_v9->SetLineWidth(2);

  h_v15->GetYaxis()->SetTitle("Events");
  h_v15->GetYaxis()->SetTitleSize(0.08);
  h_v15->GetYaxis()->SetTitleOffset(0.8);
  h_v15->GetXaxis()->SetLabelSize(0);
  h_v15->GetYaxis()->SetLabelSize(0.07);
  h_v15->GetXaxis()->SetNdivisions(n_divisions);

  if (ymax > ymin) { // Apply only if Y-axis range is specified
    h_v15->GetYaxis()->SetRangeUser(ymin, ymax);
  }

  h_v15->Draw("hist");
  h_v9->Draw("same hist");

  TLatex* latex = new TLatex();
  latex->SetTextSize(0.05);
  latex->DrawLatexNDC(0.15, 0.93, "CMS #font[52]{Private Work (Simulation)}");

  legend->Draw();

  TLatex* label = new TLatex();
  label->SetNDC(); 
  label->SetTextAlign(22); 
  label->SetTextFont(62);
  label->SetTextSize(0.06); 
  label->DrawLatex(0.82, 0.70, "t#bar{t}");

  // Draw in bottom pad
  bpad->cd();
  
  h_ratio->SetStats(0);
  h_ratio->SetTitle("");
  h_ratio->SetMarkerStyle(20);

  h_ratio->GetXaxis()->SetTitle(xtitle);
  h_ratio->GetXaxis()->SetLabelSize(0.12);
  h_ratio->GetXaxis()->SetTitleSize(0.16);
  h_ratio->GetXaxis()->SetTitleOffset(1.0);
  h_ratio->GetXaxis()->SetNdivisions(n_divisions);
  h_ratio->GetXaxis()->SetTitleFont(62);

  h_ratio->GetYaxis()->SetTitle("v15 / v9");
  h_ratio->GetYaxis()->SetRangeUser(0.1, 1.9);
  h_ratio->GetYaxis()->SetNdivisions(505);
  h_ratio->GetYaxis()->SetLabelSize(0.15);
  h_ratio->GetYaxis()->SetTitleSize(0.13);
  h_ratio->GetYaxis()->CenterTitle(true);
  h_ratio->GetYaxis()->SetTitleOffset(0.5);
  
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

  valid_v9v15_skimmed_tt_complete(year, mass);

  return 0;
}
