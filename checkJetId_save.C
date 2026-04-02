#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <iostream>
#include <vector>
#include <cmath>

// 함수 이름을 저장 기능이 포함된 이름으로 변경했습니다.
void checkJetId_and_save(const char* fileName) {
    // 파일 열기
    TFile* f = TFile::Open(fileName);
    if (!f || f->IsZombie()) {
        std::cout << "DEBUG: ### FATAL! Cannot open file " << fileName << std::endl;
        return;
    }
    std::cout << "DEBUG: Successfully opened file: " << fileName << std::endl;

    // 트리 가져오기
    TTree* tree = (TTree*)f->Get("Events");
    if (!tree) {
        std::cout << "DEBUG: ### FATAL! Cannot find TTree 'Events' in the file." << std::endl;
        f->Close();
        return;
    }
    std::cout << "DEBUG: Successfully found TTree 'Events'." << std::endl;

    // 브랜치와 변수 연결
    Int_t nJet;
    Float_t Jet_pt[100];
    Float_t Jet_eta[100];
    UChar_t Jet_jetId[100];

    tree->SetBranchAddress("nJet", &nJet);
    tree->SetBranchAddress("Jet_pt", Jet_pt);
    tree->SetBranchAddress("Jet_eta", Jet_eta);
    tree->SetBranchAddress("Jet_jetId", Jet_jetId);
    
    // 스타일 설정
    gStyle->SetOptStat(0);

    // 히스토그램 선언
    TH2D* h2_pt_vs_id = new TH2D("h2_pt_vs_id", "Jet_jetId vs Jet_pt;Jet p_{T} [GeV];Jet_jetId", 100, 0, 2000, 8, -0.5, 7.5);
    TH1D* h1_pt_all = new TH1D("h1_pt_all", "Jet p_{T} distribution;Jet p_{T} [GeV];Jets", 100, 0, 2000);
    TH1D* h1_pt_id_pass = new TH1D("h1_pt_id_pass", "Jet p_{T} (ID Pass);Jet p_{T} [GeV];Jets", 100, 0, 2000);
    TH1D* h1_pt_id_fail = new TH1D("h1_pt_id_fail", "Jet p_{T} (ID Fail);Jet p_{T} [GeV];Jets", 100, 0, 2000);
    
    h1_pt_all->SetLineColor(kBlack);
    h1_pt_id_pass->SetLineColor(kBlue);
    h1_pt_id_fail->SetLineColor(kRed);

    // 이벤트 루프
    Long64_t nEntries = tree->GetEntries();
    std::cout << "DEBUG: Total entries in TTree: " << nEntries << std::endl;
    for (Long64_t i = 0; i < nEntries; ++i) {
        if (i % 10000 == 0) std::cout << "Processing entry " << i << "/" << nEntries << std::endl;
        tree->GetEntry(i);

        for (UInt_t j = 0; j < nJet; ++j) {
            if (std::abs(Jet_eta[j]) > 2.4) continue;

            float pt = Jet_pt[j];
            int id = Jet_jetId[j];

            h2_pt_vs_id->Fill(pt, id);
            h1_pt_all->Fill(pt);

            if (id == 2 || id == 6) {
                h1_pt_id_pass->Fill(pt);
            } else {
                h1_pt_id_fail->Fill(pt);
            }
        }
    }
    std::cout << "DEBUG: Event loop finished." << std::endl;

    // --- 결과 그리기 및 저장 ---

    // 1. 2D 히스토그램 그리기 및 저장
    TCanvas* c1 = new TCanvas("c1", "Jet_jetId vs Jet_pt", 800, 600);
    c1->SetLogx();
    h2_pt_vs_id->Draw("COLZ");
    c1->SaveAs("jet_id_vs_pt_2D.png"); // ### 파일로 저장하는 라인 추가 ###

    // 2. 1D pT 분포 그리기 및 저장
    TCanvas* c2 = new TCanvas("c2", "Jet pT distributions", 800, 600);
    c2->SetLogy();
    h1_pt_all->Draw("hist");
    h1_pt_id_pass->Draw("hist same");
    h1_pt_id_fail->Draw("hist same");
    TLegend* leg = new TLegend(0.6, 0.7, 0.9, 0.9);
    leg->AddEntry(h1_pt_all, "All Jets (|#eta|<2.4)", "l");
    leg->AddEntry(h1_pt_id_pass, "ID Pass (ID=2,6)", "l");
    leg->AddEntry(h1_pt_id_fail, "ID Fail (ID=0,4,...)", "l");
    leg->Draw();
    c2->SaveAs("jet_pt_distributions_1D.png"); // ### 파일로 저장하는 라인 추가 ###

    // 3. pT에 따른 ID 실패율 (Ratio Plot) 그리기 및 저장
    TCanvas* c3 = new TCanvas("c3", "Jet ID Failure Rate vs pT", 800, 600);
    c3->SetGrid();
    TH1D* h1_ratio_fail = (TH1D*)h1_pt_id_fail->Clone("h1_ratio_fail");
    h1_ratio_fail->Divide(h1_pt_all);
    h1_ratio_fail->SetTitle("Jet ID Failure Rate vs p_{T};Jet p_{T} [GeV];Failure Rate (Fail/All)");
    h1_ratio_fail->SetYTitle("Failure Rate (Fail/All)");
    h1_ratio_fail->SetMinimum(0.0);
    h1_ratio_fail->SetMaximum(1.0);
    h1_ratio_fail->SetMarkerStyle(20);
    h1_ratio_fail->SetMarkerColor(kRed);
    h1_ratio_fail->SetLineColor(kRed);
    h1_ratio_fail->Draw("ep");
    c3->SaveAs("jet_id_failure_rate.png"); // ### 파일로 저장하는 라인 추가 ###
    
    std::cout << "Plots have been saved to .png files in the current directory." << std::endl;

    // 파일 닫기
    f->Close();
    delete f;
}
