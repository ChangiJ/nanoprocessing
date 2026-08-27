// ------------------------------------
// Author : Jae Hyeok Yoo
//          jaehyeokyoo@korea.ac.kr
//          jae.hyeok.yoo@cern.ch
//          2019.10.28
// ------------------------------------
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <sstream> // for stringstream
#include <chrono>
#include <iomanip>       // [ETA] for std::setprecision in progress/ETA reporting
#include <unordered_set> // [OPT] O(1) processed-file lookup in main()

#include "TROOT.h"
#include "TError.h"   // [OUT] gErrorIgnoreLevel to silence harmless ROOT warnings
#include "TMath.h"
#include "TFile.h"
#include "TTree.h"
#include "TMath.h"
#include "TSystem.h"
#include "TH2F.h"
#include "TEllipse.h"
#include "TCanvas.h"
#include "TDirectory.h"
#include "TBranch.h"
#include "TString.h"
#include "TLorentzVector.h"
#include "TChain.h"
#include "TObjString.h"

// JEC
#include "JetCorrectorParameters.h"
#include "JetCorrectionUncertainty.h"
#include "FactorizedJetCorrector.h"

// fastjet
#include <fastjet/PseudoJet.hh>
#include <fastjet/ClusterSequence.hh>
// btag
#include "BTagCalibrationStandalone.h"

//#include "utilities.h" // included in jetTools.h  
#include "jetTools.h"  
#include "mcTools_Run3.h"  
#include "lepTools.h"  
#include "inJSON.h"  

#include "correction.h" // CG 260501 Jet Veto Map

// --- compile --- 
// g++  process_nano2024.cpp \
     JetCorrectorParameters.cpp \
     FactorizedJetCorrector.cpp \
     SimpleJetCorrector.cpp \
     JetCorrectionUncertainty.cpp \
     SimpleJetCorrectionUncertainty.cpp \
     BTagCalibrationStandalone.cpp \
     `fastjet-config --cxxflags --libs --plugins` \
     `root-config --cflags --glibs` \
     -o process_nano2024.exe

// --- run -------
// ./process_nano2024.exe /xrootd/store/mc/RunIISummer16NanoAODv4/SMS-T1tbs_RPV_mGluino1600_TuneCUETP8M1_13TeV-madgraphMLM-pythia8/NANOAODSIM/PUMoriond17_Nano14Dec2018_102X_mcRun2_asymptotic_v6_ext1-v1/ root://cms-xrdr.private.lo:2094//xrd/store/user/jaehyeok/2016v4/2019_12_06/ SMS-T1tbs_RPV_mGluino1600_TuneCUETP8M1 flist_outputdir_2016v4_2019_11_07.txt


using namespace std;

const bool DEBUG = false; 

// JEC  
FactorizedJetCorrector *JetCorrector;
JetCorrectionUncertainty *JecUnc;

// ============================================================================
// [JERC] Run3 JEC + JER via correctionlib (replaces txt FactorizedJetCorrector /
//   JetCorrectionUncertainty). Structure follows the JERC ApplicationTutorial
//   (JecApplication.cpp). JSON files/keys below are PLACEHOLDERS -- FIXME.
// ============================================================================
static inline double j_dPhi(double a,double b){ double d=a-b; while(d>M_PI)d-=2*M_PI; while(d<-M_PI)d+=2*M_PI; return d; }
static inline double j_dR (double e1,double p1,double e2,double p2){ double de=e1-e2,dp=j_dPhi(p1,p2); return std::sqrt(de*de+dp*dp); }
struct JercRefs {
  std::unique_ptr<correction::CorrectionSet> cs_jerc;   // owns jet_jerc.json corrections
  std::unique_ptr<correction::CorrectionSet> cs_smear;  // owns jer_smear.json JERSmear tool
  correction::Correction::Ref l1, l2, l2l3res;          // JEC levels (l2l3res: DATA only)
  correction::Correction::Ref jesTotal;                 // JES Total uncertainty
  correction::Correction::Ref jerReso, jerSF, jerSFunc, jerSmear; // JER resolution / SF / smear tool
  bool phiDepL2=false;    // Run3 phi-dependent L2Relative (2023 BPix) ?
  bool runBasedRes=true;  // L2L3Residual takes run number as first arg ?
};
static JercRefs loadJerc(const TString& year, const TString& inputfile, bool isData){  // https://cms-jerc.web.cern.ch/Recommendations/#jet-energy-scale
  JercRefs R;
  std::string jerc_json, smear_json, jesTag, jerTag;
  bool isD = inputfile.Contains("BPix") || inputfile.Contains("Run2023D");
  if(year=="2022"){
    bool ee = inputfile.Contains("EE")||inputfile.Contains("Run2022E")||inputfile.Contains("Run2022F")||inputfile.Contains("Run2022G");
    jerc_json = ee?"data/Run3/jec/jet_jerc_Summer22EE.json":"data/Run3/jec/jet_jerc_Summer22.json";
    jesTag    = ee?"Summer22EE_22Sep2023_V4":"Summer22_22Sep2023_V4";
    jerTag    = ee?"Summer22EE_22Sep2023_JRV2":"Summer22_22Sep2023_JRV2";
    R.phiDepL2 = false;   // 2022 L2Relative is eta-only (verified)
  } else if(year=="2023"){
    jerc_json = isD?"data/Run3/jec/jet_jerc_Summer23BPix.json":"data/Run3/jec/jet_jerc_Summer23.json";
    jesTag    = isD?"Summer23BPixPrompt23_V4":"Summer23Prompt23_V4";
    jerTag    = isD?"Summer23BPixPrompt23_RunD_JRV3":"Summer23Prompt23_RunCv1234_JRV3";
    R.phiDepL2 = isD;     // *** ONLY Run2023D (BPix) L2Relative is phi-dependent -> the BPix fix; RunC is eta-only ***
  } else if(year=="2024"){
    jerc_json = "data/Run3/jec/jet_jerc_Summer24.json";
    jesTag    = "Summer24Prompt24_V5";
    jerTag    = "Summer24Prompt24_JRV2";
    R.phiDepL2 = true;    // 2024 L2Relative is phi-dependent
  } else if(year=="2025"){
    jerc_json = "data/Run3/jec/jet_jerc_Summer24Prompt25.json";
    jesTag    = "Summer24Prompt25_V3";
    jerTag    = "Summer24Prompt25_JRV2";
    R.phiDepL2 = true;
  }
  smear_json = "data/Run3/jec/jer_smear.json"; // https://cms-jerc.web.cern.ch/JER/#smearing-procedures
  R.cs_jerc  = correction::CorrectionSet::from_file(jerc_json);
  R.cs_smear = correction::CorrectionSet::from_file(smear_json);
  const std::string J="_AK4PFPuppi";                          // Run3 default jet = AK4 PFPuppi
  const std::string DM = isData ? "_DATA_" : "_MC_";          // data uses DATA-derived L1/L2, MC uses MC
  R.l1       = R.cs_jerc->at(jesTag+DM+"L1FastJet"        +J);  // pileup/offset subtraction
  R.l2       = R.cs_jerc->at(jesTag+DM+"L2Relative"       +J);  // eta(-phi) response flattening
  if(isData) R.l2l3res = R.cs_jerc->at(jesTag+"_DATA_L2L3Residual"+J); // data-only residual (run-based)
  R.jesTotal = R.cs_jerc->at(jesTag+"_MC_Total"          +J);  // JES total uncertainty
  R.jerReso  = R.cs_jerc->at(jerTag+"_MC_PtResolution"   +J);  // JER resolution sigma
  R.jerSF    = R.cs_jerc->at(jerTag+"_MC_ScaleFactor"    +J);  // JER data/MC scale factor (nominal)
  R.jerSFunc = R.cs_jerc->at(jerTag+"_MC_SFUncertainty"  +J);  // JER SF uncertainty (for up/down)
  R.jerSmear = R.cs_smear->at("JERSmear");                     // stochastic/scaling smear tool
  return R;
}
// JES NOMINAL factor relative to the NanoAOD pT: pt_corr = pt_nano * jecNominalFactor(...)
// Ref: https://gitlab.cern.ch/cms-analysis/jme/jerc-application-tutorial/-/blob/64b24f33490079072c4d0caf16a5b3581bf126d4/JecApplication.cpp#L140-205 [line 85-117]
static double jecNominalFactor(const JercRefs& R, bool isData, double pt_nano,
                               double eta,double phi,double area,double rho,double rawFactor,double run){
  if(pt_nano<=0.0) return 1.0;
  double pt = pt_nano*(1.0-rawFactor);                       // undo NanoAOD JEC -> RAW pT
  pt *= R.l1->evaluate({area,eta,pt,rho});                   // L1FastJet (needs area,rho)
  pt *= R.phiDepL2 ? R.l2->evaluate({eta,phi,pt})            // L2Relative -- Run3 phi-dependent branch
                   : R.l2->evaluate({eta,pt});               //            -- eta-only branch
  if(isData) pt *= R.runBasedRes ? R.l2l3res->evaluate({run,eta,pt})  // L2L3Residual -- DATA ONLY
                                 : R.l2l3res->evaluate({eta,pt});
  return pt/pt_nano;                                         // scale w.r.t. the nano pT
}
// JES fractional uncertainty evaluated at the post-JES pT (up=pt*(1+d), down=pt*(1-d))
static double jesUncDelta(const JercRefs& R,double eta,double pt_jes){ return R.jesTotal->evaluate({eta,pt_jes}); }
// JER smear factor (MC only). var="nom"/"up"/"down". genpt<0 -> stochastic smear.
static double jerSmearFactor(const JercRefs& R,const std::string& var,double pt_jes,double eta,double phi,
                             double rho,double genpt,double geneta,double genphi,unsigned long long event){
  const double reso = R.jerReso->evaluate({eta,pt_jes,rho});           // relative sigma_JER
  double sf         = R.jerSF->evaluate({eta,pt_jes});                 // JER SF (nominal; SF has no syst axis)
  if(var=="up"||var=="down"){                                          // up/down from a SEPARATE SFUncertainty correction
    const double u  = R.jerSFunc->evaluate({eta,pt_jes});
    sf *= (var=="up") ? (1.0+u) : (1.0-u);
  }
  double genForSmear=-1.0;                                             // -1 => stochastic branch
  if(genpt>0.0 && j_dR(eta,phi,geneta,genphi)<0.2 && std::fabs(pt_jes-genpt)<3.0*reso*pt_jes) genForSmear=genpt; // hybrid match
  const double f = R.jerSmear->evaluate({pt_jes,eta,genForSmear,rho,(int)event,reso,sf}); // EventID(int) seeds the RNG
  return (std::isfinite(f)&&f>0.0)?f:1.0;
}

//TFile *electronSF;
//TFile *muonSF;

void process_nano_Run3(TString inputfile, TString outputdir, float sumWeights, TString samplename, int nfiles, int &filenumber, TString year)
{
  //
  filenumber++;
  //
//  int year    = 0;

  // [OUT] robust TAG = dataset directory name (the component just before /NANOAODSIM).
  //       (old logic broke here: "Run3" was matched inside ".../mcRun3_..." -> empty TAG)
  TString tag = inputfile;
  Int_t idxNano = tag.Index("/NANOAODSIM");
  if(idxNano != -1) tag.Remove(idxNano);            // drop the "/NANOAODSIM/..." tail
  Int_t idxSlash = tag.Last('/');
  if(idxSlash != -1) tag.Remove(0, idxSlash+1);     // keep only the last path component

  if(filenumber==1) cout<< "TAG             : " <<tag<< endl;

  if(filenumber==1) cout << " year: " << year << endl;
  bool isData = false;
  if(inputfile.Contains("JetHT") || samplename.Contains("JetHT"))            isData = true;
  if(inputfile.Contains("JetMET") || samplename.Contains("JetMET"))            isData = true;
  if(inputfile.Contains("SingleMuon") || samplename.Contains("SingleMuon"))  isData = true;
  if(filenumber==1) cout << " is data?: " << isData << endl;

  // size of fat jets
  float Rparam = 1.2;
  
  // cross section (same for every file of a process): suppress getXsec's per-file cout,
  // and print it once with the process name instead of the input-file path.
  std::streambuf* xsec_coutbuf = std::cout.rdbuf();
  std::ostringstream xsec_nullbuf; std::cout.rdbuf(xsec_nullbuf.rdbuf());
  float xsec = getXsec(inputfile);
  std::cout.rdbuf(xsec_coutbuf);
  if(filenumber==1) cout << "cross section for " << samplename << " =  " << xsec << " fb" << endl;

  // ------------------------------------------------------------------
  // set up btag sf
  // ------------------------------------------------------------------
  // setup calibration + reader
  TFile *f_btef = nullptr;   // [FIX] init to null: for DATA it is never allocated,
                             //       so 'delete f_btef' at cleanup must be a safe no-op
  if(!isData){
    if(year=="2022")     f_btef = new TFile("btagEfficiency/ultralegacy/ptetabinned/2023/btag_sample_for_2023.root","READ"); // [nominal] 2022 배경 효율 파일 부재 -> 2023 placeholder 잠정 (b-tag SF는 weight=w_lumi로 discard)
    else if(year=="2023")f_btef = new TFile("btagEfficiency/ultralegacy/ptetabinned/2023/btag_sample_for_2023.root","READ");
    else if(year=="2024")f_btef = new TFile("btagEfficiency/ultralegacy/ptetabinned/2023/btag_sample_for_2023.root","READ"); // 2024 placeholder = 2023 eff
    else if(year=="2025")f_btef = new TFile("btagEfficiency/ultralegacy/ptetabinned/2023/btag_sample_for_2023.root","READ"); // 2025 placeholder = 2023 eff (MC only; 2025 is data now)
    if(filenumber==1 && f_btef) cout << "btagEfficiency file: " << f_btef->GetName() << endl;
  }

  string csvfile;
  if(year=="2016") csvfile = "data/prelegacy/DeepCSV_2016LegacySF_V1.csv"; //for loose cuts only 
  //else if(year=="2017") csvfile = "data/prelegacy/DeepCSV_94XSF_V5_B_F.csv"; // V5 is the same as V4 except for iterative fit. Since we don't use iterative fit, we can use V4 instead of V5. It seems that ROOT can not read formula of V5.
  //else if(year=="2018") csvfile = "data/prelegacy/DeepCSV_102XSF_V2.csv"; // S/A
  else if(year=="2017") csvfile = "data/prelegacy/DeepCSV_94XSF_V4_B_F.csv";
  else if(year=="2018") csvfile = "data/prelegacy/DeepCSV_102XSF_V1.csv";
  else if(year=="UL2016_preVFP") csvfile = "data/ultralegacy/wp_deepCSV_UL2016_preVFP.csv";
  else if(year=="UL2016") csvfile = "data/ultralegacy/wp_deepCSV_UL2016.csv";
  else if(year=="UL2017") csvfile = "data/ultralegacy/wp_deepCSV_UL2017.csv";
  else if(year=="UL2018") csvfile = "data/ultralegacy/wp_deepCSV_UL2018.csv";
  else if(year=="2022") csvfile = "data/ultralegacy/wp_deepCSV_UL2018.csv"; //FIXME Run3
  else if(year=="2023") csvfile = "data/ultralegacy/wp_deepCSV_UL2018.csv"; //FIXME Run3
  else if(year=="2024") csvfile = "data/ultralegacy/wp_deepCSV_UL2018.csv"; //FIXME Run3: 'correctionlib' is needed for UParTAK4 SF
  else if(year=="2025") csvfile = "data/ultralegacy/wp_deepCSV_UL2018.csv"; //FIXME Run3 (2025 = v15 like 2024)
  if(filenumber==1) cout << " btag sf file: " << csvfile << endl;
  BTagCalibration calib("DeepCSV", csvfile);
  /*
  BTagCalibrationReader calibreader(BTagEntry::OP_RESHAPING,  // operating point
      "central",                                              // central sys type
      {"up_hf", "down_hf", "up_lf", "down_lf"});                                // other sys types
  calibreader.load(calib, BTagEntry::FLAV_B,     "iterativefit");
  calibreader.load(calib, BTagEntry::FLAV_C,     "iterativefit");
  calibreader.load(calib, BTagEntry::FLAV_UDSG,  "iterativefit"); 
  // */
  BTagCalibrationReader calibreader(BTagEntry::OP_MEDIUM,  // operating point
      "central",                                              // central sys type
//      {"up", "down"});                                // other sys types
      {"up_uncorrelated", "down_uncorrelated", "up_correlated", "down_correlated"});                                // other sys types
  calibreader.load(calib, BTagEntry::FLAV_B,     "comb");
  calibreader.load(calib, BTagEntry::FLAV_C,     "comb");
  calibreader.load(calib, BTagEntry::FLAV_UDSG,  "incl"); 

  // Lepton SF files
  TFile *electronSF;
  if(year=="2016") electronSF = new TFile("data/prelegacy/ElectronScaleFactors_Run2016.root","read");
  else if(year=="2017") electronSF = new TFile("data/prelegacy/ElectronScaleFactors_Run2017.root","read");
  else if(year=="2018") electronSF = new TFile("data/prelegacy/ElectronScaleFactors_Run2018.root","read");
  else if(year=="UL2016_preVFP") electronSF = new TFile("data/ultralegacy/fullsim_electron_isolated_UL2016_preVFP.root","read");
  else if(year=="UL2016") electronSF = new TFile("data/ultralegacy/fullsim_electron_isolated_UL2016_postVFP.root","read");
  else if(year=="UL2017") electronSF = new TFile("data/ultralegacy/fullsim_electron_isolated_UL2017.root","read");
  else if(year=="UL2018") electronSF = new TFile("data/ultralegacy/fullsim_electron_isolated_UL2018.root","read");
  else if(year=="2022") electronSF = new TFile("data/ultralegacy/fullsim_electron_isolated_UL2018.root","read"); //FIXME Run3
  else if(year=="2023") electronSF = new TFile("data/ultralegacy/fullsim_electron_isolated_UL2018.root","read"); //FIXME Run3
  else if(year=="2024") electronSF = new TFile("data/ultralegacy/fullsim_electron_isolated_UL2018.root","read"); //FIXME Run3
  else if(year=="2025") electronSF = new TFile("data/ultralegacy/fullsim_electron_isolated_UL2018.root","read"); //FIXME Run3
    
  TFile *muonSF;
  if(year=="2016")muonSF = new TFile("data/prelegacy/TnP_NUM_MiniIsoTight_DENOM_MediumID_VAR_map_pt_eta.root","read");
  else if(year=="2017"||year=="2018")muonSF = new TFile("data/prelegacy/2017MiniIso0.2AndMediumID_SF.root","read");
  else if(year=="UL2016_preVFP")muonSF = new TFile("data/ultralegacy/fullsim_muon_isolated_UL2016_preVFP.root","read");
  else if(year=="UL2016")muonSF = new TFile("data/ultralegacy/fullsim_muon_isolated_UL2016_postVFP.root","read");
  else if(year=="UL2017")muonSF = new TFile("data/ultralegacy/fullsim_muon_isolated_UL2017.root","read");
  else if(year=="UL2018")muonSF = new TFile("data/ultralegacy/fullsim_muon_isolated_UL2018.root","read");
  else if(year=="2022")muonSF = new TFile("data/ultralegacy/fullsim_muon_isolated_UL2018.root","read"); //FIXME Run3
  else if(year=="2023")muonSF = new TFile("data/ultralegacy/fullsim_muon_isolated_UL2018.root","read"); //FIXME Run3
  else if(year=="2024")muonSF = new TFile("data/ultralegacy/fullsim_muon_isolated_UL2018.root","read"); //FIXME Run3
  else if(year=="2025")muonSF = new TFile("data/ultralegacy/fullsim_muon_isolated_UL2018.root","read"); //FIXME Run3

  // PU reweight file
//TFile *f_pu_weight = new TFile("data/ultralegacy/pileup/weight/"+year+"/pu_weight_"+samplename+"_"+year+".root","READ");
  TFile *f_pu_weight = new TFile("data/ultralegacy/pileup/weight/2023/pu_sample_for_2023.root","READ");


  // ------------------------------------------------------------------ 
  // json for DATA 
  // ------------------------------------------------------------------ 
  std::vector< std::vector<int> > VRunLumi; VRunLumi.clear();
  if(isData) 
  {
    string jsonfile;
    if(year=="2016") jsonfile = "data/prelegacy/golden_Cert_271036-284044_13TeV_23Sep2016ReReco_Collisions16.json";
    else if(year=="2017") jsonfile = "data/prelegacy/golden_Cert_294927-306462_13TeV_EOY2017ReReco_Collisions17.json";
    else if(year=="2018") jsonfile = "data/prelegacy/golden_Cert_314472-325175_13TeV_PromptReco_Collisions18.json";
    else if(year=="UL2016_preVFP"||year=="UL2016") jsonfile = "data/ultralegacy/Cert_271036-284044_13TeV_Legacy2016_Collisions16_JSON.txt";
    else if(year=="UL2017") jsonfile = "data/ultralegacy/Cert_294927-306462_13TeV_UL2017_Collisions17_GoldenJSON.txt";
    else if(year=="UL2018") jsonfile = "data/ultralegacy/Cert_314472-325175_13TeV_Legacy2018_Collisions18_JSON.txt";
    else if(year=="2022") jsonfile = "data/Run3/Cert_Collisions2022_355100_362760_Golden.json";
    else if(year=="2023") jsonfile = "data/Run3/Cert_Collisions2023_366442_370790_Golden.json";
    else if(year=="2024") jsonfile = "data/Run3/Cert_Collisions2024_378981_386951_Golden.json";
    else if(year=="2025") jsonfile = "data/Run3/Cert_Collisions2025_391658_398903_Golden.json";
    //else if(year=="2022") jsonfile = "data/Run3/Cert_Collisions2022_355100_362760_Muon.json";    // For Muon dataset
    else {
      cout << "[Error] No proper choice of JSON files!!" << endl;
      return ;
    }
    VRunLumi = MakeVRunLumi(jsonfile); 
    if(filenumber==1) cout << "json file : " << jsonfile << endl;
  } 
  else if(filenumber==1) cout << "[MJ Analysis] No JSON files applied because it is MC" << endl;

//================== CG 260501 Jet Veto Map ===================================================
  std::unique_ptr<correction::CorrectionSet> cset_veto;
  correction::Correction::Ref jetVetoMap;
  // vetomap json [https://cms-analysis-corrections.docs.cern.ch/#24cdereprocessingfghiprompt-summer24]
  {
    std::string veto_json = "", veto_name = "";
    if(year=="2025"){
      veto_json = "data/Run3/jec/Summer24Prompt25_RunCDEFG_V1.json";
      veto_name = "Summer24Prompt25_RunCDEFG_V1";
    }
    else if(year=="2024"){
      veto_json = "data/Run3/jec/jetvetomaps.json";
      veto_name = "Summer24Prompt24_RunBCDEFGHI_V1";
    }
    else if(year=="2023"){
      bool isD = inputfile.Contains("BPix") || inputfile.Contains("Run2023D");
      veto_json = isD ? "data/Run3/jec/jetvetomaps_Summer23BPix.json"          // 23DSep23-Summer23BPix (ver.26.06.05)
                      : "data/Run3/jec/jetvetomaps_Summer23.json";             // 23CSep23-Summer23 (ver.26.06.05)
      veto_name = isD ? "Summer23BPixPrompt23_RunD_V1"                         // Run D (BPix) — 확정
                      : "Summer23Prompt23_RunC_V1";                            // Run C — JSON "name" 확인
    }
    else if(year=="2022"){
      bool isEFG = inputfile.Contains("Summer22EE") || inputfile.Contains("22EE")
                || inputfile.Contains("Run2022E") || inputfile.Contains("Run2022F") || inputfile.Contains("Run2022G");
      veto_json = isEFG ? "data/Run3/jec/jetvetomaps_Summer22EE.json"          // 22EFGSep23-Summer22EE
                        : "data/Run3/jec/jetvetomaps_Summer22.json";           // 22CDSep23-Summer22
      veto_name = isEFG ? "Summer22EE_23Sep2023_RunEFG_V1"                     // Run EFG — JSON "name" 확인
                        : "Summer22_23Sep2023_RunCD_V1";                       // Run CD — JSON "name" 확인
    }
    if(veto_name != ""){
      if(filenumber==1) cout << "Loading Jet Veto Map: " << veto_name << " <- " << veto_json << endl;
      cset_veto  = correction::CorrectionSet::from_file(veto_json);
      jetVetoMap = cset_veto->at(veto_name);
    }
  }
//================== CG 260501 Jet Veto Map ===================================================

  // ------------------------------------------------------------------ 
  bool useJerc = (year=="2022"||year=="2023"||year=="2024"||year=="2025"); // Run3 only
  JercRefs Rjerc;
  if(useJerc){
    if(filenumber==1) cout << "[JERC] loading Run3 JEC+JER correctionlib for year " << year << endl;
    Rjerc = loadJerc(year, inputfile, isData);   // FIXME: needs data/Run3/jec/jet_jerc_*.json.gz + jer_smear.json.gz
  }

  // Get tree from a nanoaod file 
  // ------------------------------------------------------------------ 
  TFile *f = TFile::Open(inputfile, "READ");
  TTree *tree = (TTree*)f->Get("Events");

  // [OPT] Enable ROOT prefetch cache to cut per-event disk I/O for NanoAOD
  tree->SetCacheSize(128*1024*1024);   // 128 MB
  tree->AddBranchToCache("*", true);
  tree->StopCacheLearningPhase();
  //
  // set address of variables to read
  // 
  // global
  ULong64_t   event_  = 0;
  UInt_t      run_    = 0;
  UInt_t      ls_     = 0;
  Float_t     MET_pt  = 0;
  Float_t     MET_phi = 0;
  Float_t     Pileup_nTrueInt = 0; 
  Int_t       Pileup_nPU = 0;
  Float_t     Rho_fixedGridRhoFastjetAll = 0; 
  // deepTag
//  Float_t     FatJet_deepTagMD_TvsQCD[200];
//  Float_t     FatJet_deepTag_TvsQCD[200];
  Float_t     FatJet_particleNetWithMass_TvsQCD[200]; // CG
  // weights
  Float_t     btagWeight_CSVV2 = 1;
  Float_t     btagWeight_DeepCSVB = 1;
  Float_t     genWeight        = 1;
  //LHE HT incomming
  Float_t     LHE_HTIncoming = 0;
  Float_t     L1PreFiringWeight_Dn = 1;
  Float_t     L1PreFiringWeight_Nom = 1;
  Float_t     L1PreFiringWeight_Up = 1;
  Float_t     L1PreFiringWeight_ECAL_Dn = 1;
  Float_t     L1PreFiringWeight_ECAL_Nom = 1;
  Float_t     L1PreFiringWeight_ECAL_Up = 1;
  Float_t     L1PreFiringWeight_Muon_StatDn = 1;
  Float_t     L1PreFiringWeight_Muon_StatUp = 1;
  Float_t     L1PreFiringWeight_Muon_SystDn = 1;
  Float_t     L1PreFiringWeight_Muon_SystUp = 1;
  Float_t     L1PreFiringWeight_Muon_Nom = 1;
  //LHE Scale Weight
  Float_t     LHEScaleWeight[9];
  // MC 
  Int_t  nGenPart=0;
  Float_t GenPart_eta[500];  
  Float_t GenPart_mass[500]; 
  Float_t GenPart_phi[500];  
  Float_t GenPart_pt[500];   
  Short_t   GenPart_genPartIdxMother[500]; // CG
  Int_t   GenPart_pdgId[500]; 
  Int_t   GenPart_status[500];
  UShort_t   GenPart_statusFlags[500];
  // leptons   // 25 -> 100 for testing
  Int_t  nElectron=0;  // CG, Originally UInt_t
  Float_t Electron_pt[200];         
  Float_t Electron_eta[200];  
  Float_t Electron_phi[200]; 
  Float_t Electron_mass[200]; 
  Float_t Electron_dz[200];
  Float_t Electron_dxy[200];
  UChar_t   Electron_cutBased[200];  // cut-based ID Fall17 V2: susy recommendation, use medium(https://github.com/richstu/babymaker/blob/master/bmaker/src/lepton_tools.cc#L289)
  //Int_t   Electron_cutBased_Spring15[200];  // Spring15 ID to compare with AN-2016/187 (1L MJ 2016 data)  
//  Bool_t  Electron_mvaFall17V2noIso_WP90[200];
  Bool_t Electron_mvaNoIso_WP90[200]; //CG
  Short_t   Electron_jetIdx[200];    // index of the associated jet (-1 if none)  
  Int_t   Electron_pdgId[200];   
  Float_t   Electron_miniPFRelIso_all[200];   
  Float_t   Electron_pfRelIso03_all[200];   
  Int_t   Electron_vidNestedWPBitmap[200];   
  //Int_t   Electron_vidNestedWPBitmapSpring15[200];   
  Int_t  nMuon=0; // CG changed, originally, UInt_t 
  Float_t Muon_pt[200]; 
  Float_t Muon_eta[200];  
  Float_t Muon_phi[200]; 
  Float_t Muon_mass[200]; 
  Float_t Muon_dz[200]; 
  Float_t Muon_dxy[200]; 
  Bool_t  Muon_mediumId[200];  // medium id taken from babymaker: https://github.com/richstu/babymaker/blob/master/bmaker/src/lepton_tools.cc#L190  
  Bool_t  Muon_mediumPromptId[200];
  Short_t Muon_jetIdx[200];    // index of the associated jet (-1 if none)  
  Int_t   Muon_pdgId[200];   
  Float_t   Muon_miniPFRelIso_all[200];   
  // jets
  Int_t     nJet=0;			// CG, Originally UInt_t, but for 22-sep, Int_t is correct  
  Float_t    Jet_pt[200];
  Float_t    Jet_eta[200];
  Float_t    Jet_phi[200];
  Float_t    Jet_m[200];
//  Float_t    Jet_btagCSVV2[200]; removed Run2 -> Run3
//  Float_t    Jet_btagDeepB[200]; removed Run2 -> Run3
  Float_t Jet_btagDeepFlavB[200]; // [merge] 2022/2023 b-tagger (DeepJet); 2024 uses Jet_btagUParTAK4B
  Float_t Jet_btagUParTAK4B[200]; // CG
//  Float_t    Jet_btagDeepC[200];
  Float_t    Jet_rawFactor[200];
  Float_t    Jet_area[200];
//  Float_t    Jet_qgl[200]; removed Run2 -> Run3
  Float_t    Jet_btagPNetQvG[200]; // CG
  Float_t    Jet_pt_jerUp[200] ={0} ;
  Float_t    Jet_pt_jerDown[200] = {0};
  UChar_t    Jet_jetId[200];		// v15에서 사라진 듯하다. CG 250921
  Short_t    Jet_genJetIdx[200];
  UInt_t     nGenJet=0;      // [JERC] GenJet collection for JER gen-matching (MC)
  Float_t    GenJet_pt[200];
  Float_t    GenJet_eta[200];
  Float_t    GenJet_phi[200];	// 이것으로 대체 가능한지 확인하기 CG 250921
  UChar_t      Jet_nElectrons[200];	// Int_t에서 변경됨
  UChar_t      Jet_nMuons[200];		// Int_t에서 변경됨
  UChar_t      Jet_hadronFlavour[200];	// Int_t에서 변경됨
  Short_t      Jet_partonFlavour[200];	// Int_t에서 변경됨

  Float_t    Jet_neEmEF[200];
  Float_t    Jet_neHEF[200];
  Float_t    Jet_muEF[200];
  Float_t    Jet_chHEF[200];
  Float_t    Jet_chEmEF[200];
  UChar_t    Jet_neMultiplicity[200];
  UChar_t    Jet_chMultiplicity[200];

  // filters 
//  Bool_t Flag_METFilters=true; 	// 없어진 듯함 CG 250921
  Bool_t Flag_goodVertices=true;
  Bool_t Flag_globalSuperTightHalo2016Filter=true;
  Bool_t Flag_HBHENoiseFilter=true;
  Bool_t Flag_HBHENoiseIsoFilter=true;
  Bool_t Flag_EcalDeadCellTriggerPrimitiveFilter=true;
  Bool_t Flag_BadPFMuonFilter=true;
  Bool_t Flag_BadPFMuonDzFilter=true;
  Bool_t Flag_eeBadScFilter=true;
  Bool_t Flag_hfNoisyHitsFilter=true;
  Bool_t Flag_ecalBadCalibFilter=true;
  // trigger 
  Bool_t HLT_PFJet450=true;
  Bool_t HLT_PFHT900=true; // removed Run2 -> Run3
  Bool_t HLT_PFHT1050=true;
  Bool_t HLT_IsoMu24=true;
  Bool_t HLT_IsoMu27=true;

  // global
  tree->SetBranchAddress("event",               &event_);
  tree->SetBranchAddress("run",                 &run_);
  tree->SetBranchAddress("luminosityBlock",     &ls_);
  tree->SetBranchAddress("MET_pt",              &MET_pt);
  tree->SetBranchAddress("MET_phi",             &MET_phi);
  tree->SetBranchAddress("Rho_fixedGridRhoFastjetAll",          &Rho_fixedGridRhoFastjetAll);
  //LHE HT incoming
  //PreFiring weight
  if(!isData && (year=="2016" || year=="2017" || year=="UL2016_preVFP" || year=="UL2016" || year=="UL2017")){
    tree->SetBranchAddress("L1PreFiringWeight_Dn",  &L1PreFiringWeight_Dn);
    tree->SetBranchAddress("L1PreFiringWeight_Nom",  &L1PreFiringWeight_Nom);
    tree->SetBranchAddress("L1PreFiringWeight_Up",  &L1PreFiringWeight_Up);
    tree->SetBranchAddress("L1PreFiringWeight_ECAL_Dn",  &L1PreFiringWeight_ECAL_Dn);
    tree->SetBranchAddress("L1PreFiringWeight_ECAL_Nom",  &L1PreFiringWeight_ECAL_Nom);
    tree->SetBranchAddress("L1PreFiringWeight_ECAL_Up",  &L1PreFiringWeight_ECAL_Up);
    tree->SetBranchAddress("L1PreFiringWeight_Muon_StatDn",  &L1PreFiringWeight_Muon_StatDn);
    tree->SetBranchAddress("L1PreFiringWeight_Muon_StatUp",  &L1PreFiringWeight_Muon_StatUp);
    tree->SetBranchAddress("L1PreFiringWeight_Muon_SystDn",  &L1PreFiringWeight_Muon_SystDn);
    tree->SetBranchAddress("L1PreFiringWeight_Muon_SystUp",  &L1PreFiringWeight_Muon_SystUp);
    tree->SetBranchAddress("L1PreFiringWeight_Muon_Nom",  &L1PreFiringWeight_Muon_Nom);
  }
  if(!isData){
    tree->SetBranchAddress("LHEScaleWeight",  &LHEScaleWeight);
    tree->SetBranchAddress("LHE_HTIncoming",  &LHE_HTIncoming);
    tree->SetBranchAddress("Pileup_nTrueInt", &Pileup_nTrueInt);
    tree->SetBranchAddress("Pileup_nPU",      &Pileup_nPU);
  }
  // deepTag
  if(!isData)
  {
//    tree->SetBranchAddress("FatJet_deepTagMD_TvsQCD",    &FatJet_deepTagMD_TvsQCD);
//    tree->SetBranchAddress("FatJet_deepTag_TvsQCD",    &FatJet_deepTag_TvsQCD);
      tree->SetBranchAddress("FatJet_particleNetWithMass_TvsQCD", &FatJet_particleNetWithMass_TvsQCD); // CG
  }
  // weights 
  if(!isData){
//    tree->SetBranchAddress("btagWeight_CSVV2",    &btagWeight_CSVV2);
//    tree->SetBranchAddress("btagWeight_DeepCSVB",    &btagWeight_DeepCSVB);
  }
  // MC 
  if(!isData)
  {
    tree->SetBranchAddress("genWeight",           &genWeight);
    tree->SetBranchAddress("nGenPart",            &nGenPart);
    tree->SetBranchAddress("GenPart_eta",         &GenPart_eta);
    tree->SetBranchAddress("GenPart_mass",        &GenPart_mass);
    tree->SetBranchAddress("GenPart_pt",          &GenPart_pt);
    tree->SetBranchAddress("GenPart_phi",         &GenPart_phi);
    tree->SetBranchAddress("GenPart_genPartIdxMother",  &GenPart_genPartIdxMother);
    tree->SetBranchAddress("GenPart_pdgId",       &GenPart_pdgId);
    tree->SetBranchAddress("GenPart_status",      &GenPart_status); // Particle status. 1=stable
    tree->SetBranchAddress("GenPart_statusFlags", &GenPart_statusFlags); // don't know what this variable is
  }
  // leptons 
  tree->SetBranchAddress("nElectron",           &nElectron);
  tree->SetBranchAddress("Electron_pt",         &Electron_pt);
  tree->SetBranchAddress("Electron_eta",        &Electron_eta);
  tree->SetBranchAddress("Electron_phi",        &Electron_phi);
  tree->SetBranchAddress("Electron_mass",       &Electron_mass);
  tree->SetBranchAddress("Electron_dxy",        &Electron_dxy);
  tree->SetBranchAddress("Electron_dz",         &Electron_dz);
  tree->SetBranchAddress("Electron_cutBased",   &Electron_cutBased);
  //tree->SetBranchAddress("Electron_cutBased_Spring15",   &Electron_cutBased_Spring15);
//  tree->SetBranchAddress("Electron_mvaFall17V2noIso_WP90",   &Electron_mvaFall17V2noIso_WP90);
  tree->SetBranchAddress("Electron_mvaNoIso_WP90", &Electron_mvaNoIso_WP90);
  tree->SetBranchAddress("Electron_jetIdx",     &Electron_jetIdx);
  tree->SetBranchAddress("Electron_pdgId",      &Electron_pdgId);
  tree->SetBranchAddress("Electron_miniPFRelIso_all", &Electron_miniPFRelIso_all);
  tree->SetBranchAddress("Electron_pfRelIso03_all", &Electron_pfRelIso03_all);
  tree->SetBranchAddress("Electron_vidNestedWPBitmap", &Electron_vidNestedWPBitmap);
  //tree->SetBranchAddress("Electron_vidNestedWPBitmapSpring15", &Electron_vidNestedWPBitmapSpring15);
  tree->SetBranchAddress("nMuon",               &nMuon);
  tree->SetBranchAddress("Muon_pt",             &Muon_pt);
  tree->SetBranchAddress("Muon_eta",            &Muon_eta);
  tree->SetBranchAddress("Muon_phi",            &Muon_phi);
  tree->SetBranchAddress("Muon_mass",           &Muon_mass);
  tree->SetBranchAddress("Muon_dxy",            &Muon_dxy);
  tree->SetBranchAddress("Muon_dz",             &Muon_dz);
  tree->SetBranchAddress("Muon_mediumId",       &Muon_mediumId);
  tree->SetBranchAddress("Muon_mediumPromptId", &Muon_mediumPromptId);
  tree->SetBranchAddress("Muon_jetIdx",         &Muon_jetIdx);
  tree->SetBranchAddress("Muon_pdgId",          &Muon_pdgId);
  tree->SetBranchAddress("Muon_miniPFRelIso_all",    &Muon_miniPFRelIso_all);
  // jets
  tree->SetBranchAddress("nJet",                &nJet);
  tree->SetBranchAddress("Jet_pt",              &Jet_pt);
  tree->SetBranchAddress("Jet_eta",             &Jet_eta); 
  tree->SetBranchAddress("Jet_phi",             &Jet_phi); 
  tree->SetBranchAddress("Jet_mass",            &Jet_m); 
//  tree->SetBranchAddress("Jet_btagCSVV2",       &Jet_btagCSVV2); 
//  tree->SetBranchAddress("Jet_btagDeepB",       &Jet_btagDeepB); 
  if(year=="2022"||year=="2023") tree->SetBranchAddress("Jet_btagDeepFlavB", &Jet_btagDeepFlavB); // [merge] v12 tagger (DeepJet)
  if(year=="2024"||year=="2025") tree->SetBranchAddress("Jet_btagUParTAK4B", &Jet_btagUParTAK4B); // [merge] v15 tagger (UParTAK4)
//  tree->SetBranchAddress("Jet_btagDeepC",       &Jet_btagDeepC);
//  tree->SetBranchAddress("Jet_qgl",		&Jet_qgl);
  tree->SetBranchAddress("Jet_btagPNetQvG", &Jet_btagPNetQvG); // CG
//  tree->SetBranchAddress("Jet_pt_jerUp",	&Jet_pt_jerUp);
//  tree->SetBranchAddress("Jet_pt_jerDown",	&Jet_pt_jerDown);
  tree->SetBranchAddress("Jet_jetId",           &Jet_jetId); 
  tree->SetBranchAddress("Jet_rawFactor",       &Jet_rawFactor); // CG Jet Veto map
  tree->SetBranchAddress("Jet_area", &Jet_area); // [JERC] jet area for L1FastJet
  tree->SetBranchAddress("Jet_nElectrons",      &Jet_nElectrons); 
  tree->SetBranchAddress("Jet_nMuons",          &Jet_nMuons); 

  tree->SetBranchAddress("Jet_neEmEF", Jet_neEmEF);
  tree->SetBranchAddress("Jet_neHEF", Jet_neHEF);
  tree->SetBranchAddress("Jet_muEF", Jet_muEF);
  tree->SetBranchAddress("Jet_chHEF", Jet_chHEF);
  tree->SetBranchAddress("Jet_chEmEF", Jet_chEmEF);
  tree->SetBranchAddress("Jet_neMultiplicity", Jet_neMultiplicity);
  tree->SetBranchAddress("Jet_chMultiplicity", Jet_chMultiplicity);

  if(!isData)
  {
    tree->SetBranchAddress("Jet_hadronFlavour",   &Jet_hadronFlavour);
    tree->SetBranchAddress("Jet_genJetIdx", &Jet_genJetIdx); // [JERC] gen-jet index (MC)
    tree->SetBranchAddress("nGenJet",   &nGenJet);
    tree->SetBranchAddress("GenJet_pt", &GenJet_pt);
    tree->SetBranchAddress("GenJet_eta",&GenJet_eta);
    tree->SetBranchAddress("GenJet_phi",&GenJet_phi); 
    tree->SetBranchAddress("Jet_partonFlavour",   &Jet_partonFlavour);
  }
  // filters 
//  tree->SetBranchAddress("Flag_METFilters",                         &Flag_METFilters); // not sure if this is enough 
  tree->SetBranchAddress("Flag_goodVertices",                       &Flag_goodVertices);
  tree->SetBranchAddress("Flag_globalSuperTightHalo2016Filter",     &Flag_globalSuperTightHalo2016Filter);
  tree->SetBranchAddress("Flag_HBHENoiseFilter",                    &Flag_HBHENoiseFilter);
  tree->SetBranchAddress("Flag_HBHENoiseIsoFilter",                 &Flag_HBHENoiseIsoFilter);
  tree->SetBranchAddress("Flag_EcalDeadCellTriggerPrimitiveFilter", &Flag_EcalDeadCellTriggerPrimitiveFilter);
  tree->SetBranchAddress("Flag_BadPFMuonFilter",                    &Flag_BadPFMuonFilter);
  tree->SetBranchAddress("Flag_BadPFMuonDzFilter",                  &Flag_BadPFMuonDzFilter);
  tree->SetBranchAddress("Flag_eeBadScFilter",                      &Flag_eeBadScFilter);
  tree->SetBranchAddress("Flag_hfNoisyHitsFilter",                  &Flag_hfNoisyHitsFilter);
  tree->SetBranchAddress("Flag_ecalBadCalibFilter",                 &Flag_ecalBadCalibFilter);
  // trigger
  if(year=="2016"||year=="UL2016_preVFP"||year=="UL2016")
  {
    tree->SetBranchAddress("HLT_PFHT900",     &HLT_PFHT900);
    tree->SetBranchAddress("HLT_PFJet450",    &HLT_PFJet450);
  }
  else if(year=="2017"||year=="2018"||year=="UL2017"||year=="UL2018"||year=="2022"||year=="2023"||year=="2024"||year=="2025")
  {
    tree->SetBranchAddress("HLT_PFHT1050",    &HLT_PFHT1050);
  }
  tree->SetBranchAddress("HLT_IsoMu24",   &HLT_IsoMu24);
  tree->SetBranchAddress("HLT_IsoMu27",   &HLT_IsoMu27);

  // ------------------------------------------------------------------ 
  // New file 
  // ------------------------------------------------------------------ 
  TObjArray *tokens = inputfile.Tokenize("/"); 
  TString outputfile = (dynamic_cast<TObjString*>(tokens->At(tokens->GetEntries()-1)))->GetString();
  outputfile.ReplaceAll(".root", Form("_fatjetbaby_%s.root", samplename.Data()));

  TFile *babyFile_ = new TFile("/data3/trigeff_test/Running/"+outputfile, "RECREATE");
  // [OPT] LZ4 compression: faster write than default ZLIB, small size tradeoff
  babyFile_->SetCompressionAlgorithm(ROOT::RCompressionSetting::EAlgorithm::kLZ4);
  babyFile_->SetCompressionLevel(1);
  babyFile_->cd();
  TTree *babyTree_ = new TTree("tree", "baby ntuple from nanoaod");

  // [OUT] opening separator so consecutive files are easy to tell apart in the log
  cout << "\n========================================================================" << endl;
  cout << " processing file  : " << inputfile << endl;
  cout << " output file name : " << outputfile << endl;
  cout << " sample name      : " << samplename << endl;

  // 
  // Define new variables to write 
  // 
  // need this line because ROOT does not know vector<float>
  // one needs to generate dictionary using rootcint or 
  // just include this line 
  // [ref] http://root.cern.ch/phpBB3/viewtopic.php?t=8467
  gROOT->ProcessLine("#include <vector>"); 

  //
  // branches in the new tree
  //
  ULong64_t  event = 0;
  UInt_t   run = 0;
  UInt_t   ls = 0;

  //Global   
  float weight      =1;
  float w_btag_csv  =1;
  float w_btag_dcsv =1;
  //float w_btag_dcsv_norm =1;
  float w_pu        =1;
  float w_lumi      =1;
  float w_toppt     =1;
  float w_lep       =1;
  float w_isr       =1;
  float isr_wgt     =1;
  float isr_norm    =1;
  int nisr          =0;

  //std::vector<float> w_pdf;
  //float eff_trig;
  int npv           =-1;
  int ntrupv        =-1;
  float ntrupv_mean =-1;
  float met         =-1;
  float met_phi     =-1;
  float ht          =0;
  //float mt;
  //LHE_HTIncoming
  float lhe_ht      =-1;
  float l1pre_nom = -1;
  float l1pre_dn = -1;
  float l1pre_up = -1;

  std::vector<bool> trig;
  bool pass=true;
  bool fromGS=false;
  bool matched;
  float llp_dR;
  /*
  //MC   
  int ntruleps;
  int ntrumus;
  int ntruels;
  int ntrutaush;
  int ntrutausl;
  */
  //Leptons   
  int nleps;
  std::vector<float> leps_pt;
  std::vector<float> leps_eta;
  std::vector<float> leps_phi;
  std::vector<float> leps_miniso;
  std::vector<int>   leps_pdgid;

  int nmus;
  //int nvmus;
  std::vector<float> mus_pt;
  std::vector<float> mus_eta;
  std::vector<float> mus_phi;
  std::vector<bool>  mus_sigid;
  std::vector<float> mus_miniso;
  std::vector<float> mus_d0;
  std::vector<float> mus_dz;
  //std::vector<int> mus_charge;

  int nels;
  //int nvels;
  std::vector<float> els_pt;
  std::vector<float> els_eta;
  //std::vector<float> els_sceta;
  std::vector<float> els_phi;
  std::vector<bool>  els_sigid;
  std::vector<bool>  els_spr15_sigid;
  std::vector<float> els_miniso;
  std::vector<float> els_reliso;
  //std::vector<bool> els_ispf;
  std::vector<float> els_d0;
  std::vector<float> els_dz;
  //std::vector<int> els_charge;

  //Jets   
  int njets;
  int nbm;

  std::vector<float> jets_pt;
  std::vector<float> jets_rawfactor;
  std::vector<float> jets_eta;
  std::vector<float> jets_phi;
  std::vector<float> jets_m;
//  std::vector<float> jets_csv;
//  std::vector<float> jets_dcsvb;
  std::vector<float> jet_btagupartak4b; // CG
//  std::vector<float> jets_dcsvc;
//  std::vector<float> jets_qgl;
  std::vector<float> jets_qvsg; // CG
  std::vector<bool>  jets_id;
  std::vector<bool>  jets_islep;
  //std::vector<int>   jets_fjet_index;
  std::vector<int>   jets_hflavor;
  std::vector<bool>  jets_hem;
  std::vector<bool>  jets_pt_jerUp;
  std::vector<bool>  jets_pt_jerDown;
  // top tagging
//  std::vector<float> toptag_md_ttvsqcd;
//  std::vector<float> toptag_ttvsqcd;
  std::vector<float> toptag_ttvsqcd; // CG

  // GenParticle
  int ngen;
  std::vector<float> gen_pt;
  std::vector<float> gen_eta;
  std::vector<float> gen_phi;
  std::vector<float> gen_m;
  std::vector<int> gen_PartIdxMother;
  std::vector<int> gen_pdgId;
  std::vector<int> gen_status;
  std::vector<int> gen_statusFlags;

  //    std::vector<float> dr_bb;
  //Fat Jets   
  //    int nfjets;
  //    float mj12;
  float mj12;
  std::vector<float> fjets_pt;
  std::vector<float> fjets_eta;
  std::vector<float> fjets_phi;
  std::vector<float> fjets_m;
  std::vector<int> fjets_nconst;
  //    std::vector<float> fjets_sumcsv;
  //    std::vector<float> fjets_poscsv;
  //    std::vector<int> fjets_btags;
  //syst   
  std::vector<float> sys_bctag_uncor;
  std::vector<float> sys_bctag_cor;
  std::vector<float> sys_udsgtag_uncor;
  std::vector<float> sys_udsgtag_cor;
  std::vector<float> sys_pu;
  std::vector<float> sys_lep;
  std::vector<float> sys_mur;
  std::vector<float> sys_muf;
  std::vector<float> sys_murf;
  std::vector<float> sys_isr;
  std::vector<float> sys_ht;
  std::vector<float> sys_mj12;
  std::vector<int>   sys_njets;
  std::vector<int>   sys_nbm;
  std::vector<bool>  sys_pass;
  // trigger 
  bool trig_jet450=true; 
  bool trig_ht900=true; 
  bool trig_ht1050=true;
  bool trig_isomu24=true; 
  bool trig_isomu27=true; 
  bool pass_hbheiso=true;
  // weight
  float gen_weight = 1;

  // global
  babyTree_->Branch("run",               &run);    
  babyTree_->Branch("ls",                &ls);    
  babyTree_->Branch("event",             &event);
  babyTree_->Branch("ht",                &ht);
  babyTree_->Branch("met",               &met);
  babyTree_->Branch("ntrupv",            &ntrupv);
  babyTree_->Branch("ntrupv_mean",       &ntrupv_mean);
  babyTree_->Branch("met_phi",           &met_phi);
  babyTree_->Branch("lhe_ht",            &lhe_ht);
  babyTree_->Branch("l1pre_nom", 	 &l1pre_nom);
  babyTree_->Branch("l1pre_dn", 	 &l1pre_dn);
  babyTree_->Branch("l1pre_up",		 &l1pre_up);
  // weights 
  babyTree_->Branch("weight",            &weight);
  babyTree_->Branch("w_btag_csv",    	 &w_btag_csv);
  babyTree_->Branch("w_btag_dcsv",   	 &w_btag_dcsv);
  //babyTree_->Branch("w_btag_dcsv_norm",  &w_btag_dcsv_norm);
  babyTree_->Branch("w_lumi",            &w_lumi);
  babyTree_->Branch("w_pu",              &w_pu);
  babyTree_->Branch("w_lep",             &w_lep);
  babyTree_->Branch("xsec",		 &xsec);
  babyTree_->Branch("w_isr",		 &w_isr);
  babyTree_->Branch("isr_wgt",		 &isr_wgt);
  babyTree_->Branch("isr_norm",		 &isr_norm);
  babyTree_->Branch("nisr",		 &nisr);
  babyTree_->Branch("matched",	         &matched);
  // leptons 
  babyTree_->Branch("nleps",             &nleps);    
  babyTree_->Branch("leps_pt",           &leps_pt);    
  babyTree_->Branch("leps_eta",          &leps_eta);    
  babyTree_->Branch("leps_phi",          &leps_phi);    
  babyTree_->Branch("leps_pdgid",        &leps_pdgid);    
  babyTree_->Branch("leps_miniso",       &leps_miniso);    
  babyTree_->Branch("nmus",              &nmus);    
  babyTree_->Branch("mus_pt",            &mus_pt);    
  babyTree_->Branch("mus_eta",           &mus_eta);    
  babyTree_->Branch("mus_phi",           &mus_phi);    
  babyTree_->Branch("mus_sigid",         &mus_sigid);    
  babyTree_->Branch("mus_miniso",        &mus_miniso);    
  babyTree_->Branch("mus_d0",            &mus_d0);    
  babyTree_->Branch("mus_dz",            &mus_dz);    
  babyTree_->Branch("nels",              &nels);    
  babyTree_->Branch("els_pt",            &els_pt);    
  babyTree_->Branch("els_eta",           &els_eta);    
  babyTree_->Branch("els_phi",           &els_phi);    
  babyTree_->Branch("els_sigid",         &els_sigid);    
  babyTree_->Branch("els_spr15_sigid",   &els_spr15_sigid);    
  babyTree_->Branch("els_miniso",        &els_miniso);    
  babyTree_->Branch("els_reliso",        &els_reliso);    
  babyTree_->Branch("els_d0",            &els_d0);    
  babyTree_->Branch("els_dz",            &els_dz);    
  // jets 
  babyTree_->Branch("njets",             &njets);
  babyTree_->Branch("nbm",               &nbm);    
  babyTree_->Branch("jets_pt",           &jets_pt);    
  babyTree_->Branch("jets_rawfactor",    &jets_rawfactor); // CG Jet Veto map    
  babyTree_->Branch("jets_eta",          &jets_eta);    
  babyTree_->Branch("jets_phi",          &jets_phi);    
  babyTree_->Branch("jets_m",            &jets_m);    
//  babyTree_->Branch("jets_csv",          &jets_csv);    
//  babyTree_->Branch("jets_dcsvb",        &jets_dcsvb);    
  babyTree_->Branch("jet_btagupartak4b", &jet_btagupartak4b); // CG
//  babyTree_->Branch("jets_dcsvc",        &jets_dcsvc);
//  babyTree_->Branch("jets_qgl",		 &jets_qgl);
  babyTree_->Branch("jets_qvsg", &jets_qvsg); // CG
  babyTree_->Branch("jets_id",           &jets_id);    
  babyTree_->Branch("jets_islep",        &jets_islep);    
  babyTree_->Branch("jets_hflavor",      &jets_hflavor);    
  babyTree_->Branch("jets_hem",     	 &jets_hem);    
  babyTree_->Branch("jets_pt_jerUp",     &jets_pt_jerUp);
  babyTree_->Branch("jets_pt_jerDown",   &jets_pt_jerDown);
  //deepTag
//  babyTree_->Branch("toptag_md_ttvsqcd", &toptag_md_ttvsqcd);
//  babyTree_->Branch("toptag_ttvsqcd", &toptag_ttvsqcd);
  babyTree_->Branch("toptag_ttvsqcd", &toptag_ttvsqcd); // CG
  // fatjet
  babyTree_->Branch("mj12",              &mj12);    
  babyTree_->Branch("fjets_pt",          &fjets_pt);    
  babyTree_->Branch("fjets_eta",         &fjets_eta);    
  babyTree_->Branch("fjets_phi",         &fjets_phi);    
  babyTree_->Branch("fjets_m",           &fjets_m);    
  babyTree_->Branch("fjets_nconst",      &fjets_nconst);    
  // GenParticles
  babyTree_->Branch("ngen",              &ngen);
  babyTree_->Branch("gen_pt",            &gen_pt);
  babyTree_->Branch("gen_eta",           &gen_eta);
  babyTree_->Branch("gen_phi",           &gen_phi);
  babyTree_->Branch("gen_m",             &gen_m);
  babyTree_->Branch("gen_PartIdxMother", &gen_PartIdxMother);
  babyTree_->Branch("gen_pdgId",         &gen_pdgId);
  babyTree_->Branch("gen_status",        &gen_status);
  babyTree_->Branch("gen_statusFlags",   &gen_statusFlags);
  // filters
  babyTree_->Branch("pass",              &pass);
  babyTree_->Branch("fromGS",            &fromGS);
  babyTree_->Branch("llp_dR",            &llp_dR);
  //
  babyTree_->Branch("sys_mj12",          &sys_mj12);    
  babyTree_->Branch("sys_pu",            &sys_pu);    
  babyTree_->Branch("sys_lep",           &sys_lep);    
  babyTree_->Branch("sys_ht",            &sys_ht);    
  babyTree_->Branch("sys_nbm",           &sys_nbm);    
  babyTree_->Branch("sys_njets",         &sys_njets);    
  babyTree_->Branch("sys_mur",           &sys_mur);    
  babyTree_->Branch("sys_muf",           &sys_muf);    
  babyTree_->Branch("sys_murf",          &sys_murf);    
  babyTree_->Branch("sys_isr",           &sys_isr);    
  babyTree_->Branch("sys_bctag_uncor",   &sys_bctag_uncor);    
  babyTree_->Branch("sys_bctag_cor",     &sys_bctag_cor);    
  babyTree_->Branch("sys_udsgtag_uncor",    &sys_udsgtag_uncor);    
  babyTree_->Branch("sys_udsgtag_cor",      &sys_udsgtag_cor);    
  // triggers 
  babyTree_->Branch("trig_jet450",       &trig_jet450);    
  babyTree_->Branch("trig_ht900",        &trig_ht900);    
  babyTree_->Branch("trig_ht1050",       &trig_ht1050);    
  babyTree_->Branch("trig_isomu24",      &trig_isomu24);    
  babyTree_->Branch("trig_isomu27",      &trig_isomu27);    
  babyTree_->Branch("pass_hbheiso",      &pass_hbheiso);    
  // weight
  babyTree_->Branch("gen_weight",         &gen_weight);    


  // 
  // Histgrom : to draw eta-phi plot of energy deposit 
  //  (1) Bin size is 0.087x0.087 to mimic the size of hcal tower
  //  (2) Bin Entry is the sum over energies of PF candidates in a given bin  
  // 
  TH2F *h2 = new TH2F("h2","h2", 115, -5.0, 5.0, 72, -1*TMath::Pi(), TMath::Pi());
  // 
  // Loop over entries
  // 
  Int_t nentries = (Int_t)tree->GetEntries();
  if(DEBUG) nentries = 1;
  cout<<"The number of entries in this file is: "<<nentries<<endl;

  // [jetsurv] per-file accumulators: original NanoAOD nJet vs selected njets
  long long tot_nJet = 0, tot_njets = 0, tot_njetid = 0;

  // [ETA] timing setup for progress / ETA reporting
  static auto global_start_time = std::chrono::high_resolution_clock::now();
  if (filenumber == 1) {
      global_start_time = std::chrono::high_resolution_clock::now();
  }
  auto loop_start_time = std::chrono::high_resolution_clock::now();

  // main event loop
 for(int ievt = 0; ievt<nentries; ievt++) {

    // Counting to see progress (with ETA)
    // [TIMING] 시간 측정 코드: elapsed / rate / file ETA / total ETA 출력
  if(ievt%100000==0)
    //if(ievt%1==0)
    {
      auto current_time = std::chrono::high_resolution_clock::now();

      std::chrono::duration<double> elapsed = current_time - loop_start_time;
      std::chrono::duration<double> global_elapsed = current_time - global_start_time;

      double elapsed_sec = elapsed.count();
      double elapsed_min = elapsed_sec / 60.0;
      double rate = ievt / elapsed_sec;
      double file_progress = static_cast<double>(ievt) / nentries;
      double file_eta_min = ((nentries - ievt) / rate) / 60.0;

      double global_progress = ((filenumber - 1) + file_progress) / nfiles;
      double global_elapsed_min = global_elapsed.count() / 60.0;
      double total_eta_min = (global_elapsed_min / global_progress) - global_elapsed_min;

      double progress_percent = file_progress * 100.0;

      cout << " ...... [" << std::fixed << std::setprecision(1) << progress_percent << "%] "
           << ievt << "/" << nentries << " processed "
           << "(file " << filenumber << "/" << nfiles << ") | "
           << "Elapsed: " << std::fixed << std::setprecision(1) << elapsed_min << "m | "
           << "Rate: " << (int)rate << " evt/s | "
           << "File ETA: " << std::fixed << std::setprecision(1) << file_eta_min << "m | "
           << "Total ETA: " << std::fixed << std::setprecision(1) << total_eta_min << "m" << endl;
    }

    /*for(int i = 0; i < jets_pt.size(); i++) 
	cout<< "jets_pt: " << jets_pt[i] << endl;

    for(int i = 0; i < jets_hflavor.size(); i++ )
	cout<< "jets_hflavor: " << jets_hflavor[i] << endl;*/

    // get the entry of event ievt
    tree->GetEntry(ievt);

    // [jetsurv] raw NanoAOD jet count: sum nJet over ALL events BEFORE the Golden-JSON
    // cut below, so "NanoAOD Jets" reflects the original NanoAOD and is used as the
    // normalization (denominator) for the survival ratios printed at end of file.
    tot_nJet += nJet;

    bool passEventJetVeto = true; // CG 260501 Jet Veto Map

    // intialize baby variables
    run        =   -1;
    ls         =   -1;
    event      =   -1;
    ht         =   0;
    met        =   -1;
    met_phi    =   -1;
    ntrupv        =   0;
    ntrupv_mean   =   0;
    lhe_ht   =     -1;
    l1pre_nom = -1;
    l1pre_dn = -1;
    l1pre_up = -1;
    // weights 
    weight        =    1;
    w_lep         =    1; 
    w_lumi        =    1;
    w_btag_csv    =    1;
    w_btag_dcsv   =    1;
    w_pu          =    1;
    // leptons 
    nleps      =   0;           
    leps_pt.clear();         
    leps_eta.clear();          
    leps_phi.clear();          
    leps_pdgid.clear();          
    leps_miniso.clear();          
    nmus       =   0;           
    mus_pt.clear();         
    mus_eta.clear();          
    mus_phi.clear();          
    mus_sigid.clear();          
    mus_miniso.clear();          
    mus_d0.clear();
    mus_dz.clear();
    nels       =   0;           
    els_pt.clear();         
    els_eta.clear();          
    els_phi.clear();          
    els_sigid.clear();          
    els_spr15_sigid.clear();          
    els_miniso.clear();          
    els_reliso.clear();          
    els_d0.clear();
    els_dz.clear();
    // jets 
    njets      =   0;        
    nbm        =   0;          
    jets_pt.clear();      
    jets_rawfactor.clear();  // CG Jet Veto map 
    jets_eta.clear();      
    jets_phi.clear();      
    jets_m.clear();        
//    jets_csv.clear();      
//    jets_dcsvb.clear();      
    jet_btagupartak4b.clear(); // CG
//    jets_dcsvc.clear();
//    jets_qgl.clear();
    jets_qvsg.clear(); // CG
    jets_id.clear();      
    jets_islep.clear();     
    jets_hflavor.clear();      
    jets_hem.clear();
    jets_pt_jerUp.clear();
    jets_pt_jerDown.clear();
//    toptag_md_ttvsqcd.clear();
//    toptag_ttvsqcd.clear();
    toptag_ttvsqcd.clear(); // CG
    //
    mj12         =   0;
    fjets_pt.clear();
    fjets_eta.clear();
    fjets_phi.clear();
    fjets_m.clear();
    fjets_nconst.clear();
    //
    ngen = 0;
    gen_pt.clear();
    gen_eta.clear();
    gen_phi.clear();
    gen_m.clear();
    gen_PartIdxMother.clear();
    gen_pdgId.clear();
    gen_status.clear();
    gen_statusFlags.clear();
    //    
    pass=true;
    fromGS=false;
    //
    sys_mj12.clear();
    sys_pu.clear();
    sys_ht.clear();
    sys_lep.clear();
    sys_njets.clear();
    sys_nbm.clear();
    sys_mur.clear();
    sys_muf.clear();
    sys_murf.clear();
    sys_isr.clear();
    sys_bctag_uncor.clear();
    sys_bctag_cor.clear();
    sys_udsgtag_uncor.clear();
    sys_udsgtag_cor.clear();
    sys_pass.clear();
    //
    trig_jet450=true;
    trig_ht900=true;
    trig_ht1050=true;
    trig_isomu24=true;
    trig_isomu27=true;
    pass_hbheiso=true;
    //
    gen_weight=999;

    // apply json in data
    // [FIX] use NanoAOD run_/ls_ here: baby vars run/ls are still -1 at this point
    //       (assigned below), so the old run/ls made inJSON always return true -> filter OFF
    //if(isData && !inJSON(VRunLumi, run, ls)) continue;
    if(isData && !inJSON(VRunLumi,run_,ls_)) continue;

    //
    // global variables 
    //
    event   = event_;
    run     = run_;
    ls      = ls_;
    met     = MET_pt;
    met_phi = MET_phi; 

    ntrupv = Pileup_nPU;
    ntrupv_mean  = Pileup_nTrueInt;
    lhe_ht = LHE_HTIncoming;

    if(!isData && (year=="2016" || year=="2017" || year=="UL2016_preVFP" || year=="UL2016" || year=="UL2017")){
      l1pre_nom = L1PreFiringWeight_Nom;
      l1pre_dn = L1PreFiringWeight_Dn;
      l1pre_up = L1PreFiringWeight_Up;
    }
    else if(!isData && year == "2018" || year=="UL2018" || year=="2023" || year == "2024"){ // 250916 CG added
      l1pre_nom = 1;
      l1pre_dn = 1;
      l1pre_up = 1;
    }

    bool pnf = true;
//    pnf = ProblematicEvent(inputfile, event);
//    if(!pnf) continue;

    //
    // get electrons
    //

    vector<float> els_SFner;
    els_SFner.clear();
    float sys_lep_up   = 1;
    float sys_lep_down = 1;

    for(int iE = 0; iE < nElectron; iE++) // error point in 2018 year FIXME
    {
      els_pt.push_back(Electron_pt[iE]); 
      els_eta.push_back(Electron_eta[iE]); 
      els_phi.push_back(Electron_phi[iE]); 
      els_dz.push_back(Electron_dz[iE]);
      els_d0.push_back(Electron_dxy[iE]);
//      els_sigid.push_back(idElectron_cutBased(Electron_cutBased[iE], 3));	  // 3 = medium 
//      els_sigid.push_back(Electron_mvaFall17V2noIso_WP90[iE]);
      els_sigid.push_back(Electron_mvaNoIso_WP90[iE]); //CG
      els_miniso.push_back(Electron_miniPFRelIso_all[iE]); 
      els_reliso.push_back(Electron_pfRelIso03_all[iE]); 
      if(Electron_pt[iE]<20)  continue;           
      if(abs(Electron_eta[iE])>2.5)  continue;           
      if((abs(Electron_eta[iE])>1.442) && (abs(Electron_eta[iE])<1.556)) continue;
      //if(Electron_cutBased[iE]<3) continue;    // medium WP
//      if(!Electron_mvaFall17V2noIso_WP90[iE]) continue;
      if(!Electron_mvaNoIso_WP90[iE]) continue; // CG
      if(Electron_miniPFRelIso_all[iE]>0.1) continue; // miniso
      if(Electron_dz[iE]>0.05) continue;
      if(Electron_dxy[iE]>0.1) continue;
      els_SFner    =  getLepSF(electronSF, true, Electron_pt[iE], Electron_eta[iE], year);
      w_lep        *= els_SFner.at(0);
      sys_lep_up   *= (els_SFner.at(0)+els_SFner.at(1));
      sys_lep_down *= (els_SFner.at(0)-els_SFner.at(1));
      els_SFner.clear();

//      cout<<sys_lep_up<<" "<<sys_lep_down<<" ";

      nels++;
      leps_pt.push_back(Electron_pt[iE]); 
      leps_eta.push_back(Electron_eta[iE]); 
      leps_phi.push_back(Electron_phi[iE]); 
      leps_pdgid.push_back(Electron_pdgId[iE]); 
      leps_miniso.push_back(Electron_miniPFRelIso_all[iE]); 
      nleps++;
    } 
    
		//
    // get muons
    //

    vector<float> mus_SFner;
    mus_SFner.clear();

    for(int iM = 0; iM < nMuon; iM++)
    {
      mus_pt.push_back(Muon_pt[iM]); 
      mus_eta.push_back(Muon_eta[iM]); 
      mus_phi.push_back(Muon_phi[iM]); 
      //mus_sigid.push_back(Muon_mediumId[iM]); 
      mus_sigid.push_back(Muon_mediumPromptId[iM]); 
      mus_miniso.push_back(Muon_miniPFRelIso_all[iM]); 
      mus_d0.push_back(Muon_dz[iM]);
      mus_dz.push_back(Muon_dxy[iM]);
      if(Muon_pt[iM]<20)  continue;           
      if(abs(Muon_eta[iM])>2.4)  continue;           
      //if(!Muon_mediumId[iM]) continue;                // medium WP
      if(!Muon_mediumPromptId[iM]) continue;                // medium WP
      if(Muon_miniPFRelIso_all[iM]>0.2) continue;     // miniso 
      if(Muon_dz[iM]>0.05) continue;
      if(Muon_dxy[iM]>0.1) continue;
      
      mus_SFner    =  getLepSF(muonSF, false, Muon_pt[iM], Muon_eta[iM], year);
      w_lep        *= mus_SFner.at(0);
      sys_lep_up   *= (mus_SFner.at(0)+mus_SFner.at(1));
      sys_lep_down *= (mus_SFner.at(0)-mus_SFner.at(1));
      mus_SFner.clear();

//      cout<<sys_lep_up<<" "<<sys_lep_down<<" "<<endl;

      nmus++;
      leps_pt.push_back(Muon_pt[iM]); 
      leps_eta.push_back(Muon_eta[iM]); 
      leps_phi.push_back(Muon_phi[iM]); 
//      leps_phi.push_back(Muon_mass[iM]); 
      leps_pdgid.push_back(Muon_pdgId[iM]);
      leps_miniso.push_back(Muon_miniPFRelIso_all[iM]); 
      nleps++;
    }
    sys_lep.push_back(sys_lep_up);
    sys_lep.push_back(sys_lep_down);

 //   if(nleps!=0){cout<< nleps << " " << endl;} 
    //
    // get jets
    //
    // systematics up/down jets_pt: not stored in the babies
    std::vector<float> sys_jets_pt_up;
    std::vector<float> sys_jets_pt_down;
    std::vector<float> sys_jets_pt_jerUp;
    std::vector<float> sys_jets_pt_jerDown;
    sys_jets_pt_up.clear();
    sys_jets_pt_down.clear(); 
    sys_jets_pt_jerUp.clear();
    sys_jets_pt_jerDown.clear();
    int sys_njets_up = 0;
    int sys_njets_down = 0;
    int sys_njets_jerUp = 0;
    int sys_njets_jerDown = 0;
    int sys_nbm_up = 0;
    int sys_nbm_down = 0;
    int sys_nbm_jerUp = 0;
    int sys_nbm_jerDown = 0;
    float sys_ht_up = 0;
    float sys_ht_down = 0;
    float sys_ht_jerUp = 0;
    float sys_ht_jerDown = 0;
    float sys_mj12_up = 0;
    float sys_mj12_down = 0;
    float sys_mj12_jerUp = 0;
    float sys_mj12_jerDown = 0;
    float sys_bctag_uncor_up = 1;
    float sys_bctag_uncor_down = 1;
    float sys_bctag_cor_up = 1;
    float sys_bctag_cor_down = 1;
    float sys_udsgtag_uncor_up = 1;
    float sys_udsgtag_uncor_down = 1;
    float sys_udsgtag_cor_up = 1;
    float sys_udsgtag_cor_down = 1;
    bool hem_tf;
    // ref of HEM issue: https://twiki.cern.ch/twiki/bin/viewauth/CMS/SUSRecommendationsRun2UltraLegacy#HEM_issue_in_2018
    for(int iJ = 0; iJ < nJet; iJ++) 
    {
      hem_tf = false;
      if(year=="2018"||year=="UL2018"){//HEM effect in 2018 year
        if(isData && run>=319077 && Jet_eta[iJ]>-3.0 && Jet_eta[iJ]<-1.3 && Jet_phi[iJ]>-1.57 && Jet_phi[iJ]<-0.87) hem_tf = true;
//        if(isData /*&& run>=319077*/ && Jet_eta[iJ]>-3.0 && Jet_eta[iJ]<-1.3 && Jet_phi[iJ]>-1.57 && Jet_phi[iJ]<-0.87) hem_tf = true; // for HEM study
        if(!isData && (event%10>=0 && event%10<=5) && Jet_eta[iJ]>-3.0 && Jet_eta[iJ]<-1.3 && Jet_phi[iJ]>-1.57 && Jet_phi[iJ]<-0.87) hem_tf = true;
      }
      if(abs(Jet_eta[iJ])>6 || iJ > 50){//FIXME
//        cout<< "-- "<< Jet_pt[iJ] << " : " << Jet_eta[iJ] << " : " << Jet_phi[iJ] << " : " << Jet_m[iJ] << " : " << Jet_hadronFlavour[iJ] << " : " << Jet_btagCSVV2[iJ] << " : " << Jet_btagDeepB[iJ] << " : " << Jet_btagDeepC[iJ] << " : " << event << " --" << nJet << endl;
//        cout<< "-- "<< Jet_pt[iJ] << " : " << Jet_eta[iJ] << " : " << Jet_phi[iJ] << " : " << Jet_m[iJ] << " : " << Jet_hadronFlavour[iJ] << " : " << Jet_btagCSVV2[iJ] << " : " << Jet_btagDeepB[iJ] << " : " <<  event << " --" << nJet << endl;
//        cout<< "-- "<< Jet_pt[iJ] << " : " << Jet_eta[iJ] << " : " << Jet_phi[iJ] << " : " << Jet_m[iJ] << " : " << Jet_hadronFlavour[iJ] << " : " << jet_btag << " : " <<  event << " --" << nJet << endl;

      }
      // ===== [JERC] Run3 JEC(nominal) + JER(nominal) on this jet; keep sys factors for later =====
      double jerc_pt_nano = Jet_pt[iJ];                 // NanoAOD pT (already has central JEC)
      double jerc_pt_jec  = jerc_pt_nano;               // pT after correctionlib JEC nominal
      double jerc_jec_unc = 0.0;                        // JES fractional uncertainty (MC)
      double jerc_f_jer=1.0, jerc_f_jerUp=1.0, jerc_f_jerDn=1.0;   // JER smear factors (MC)
      if(useJerc){
        // (B) NOMINAL JEC re-derived from raw via correctionlib (L1,L2,[L2L3Res data])
        jerc_pt_jec = jerc_pt_nano * jecNominalFactor(Rjerc, isData, jerc_pt_nano, Jet_eta[iJ], Jet_phi[iJ],
                        Jet_area[iJ], Rho_fixedGridRhoFastjetAll, Jet_rawFactor[iJ], (double)run);
        if(!isData){
          jerc_jec_unc = jesUncDelta(Rjerc, Jet_eta[iJ], jerc_pt_jec);  // JES Total unc at JEC pT
          double gpt=-1.0, geta=0.0, gphi=0.0;                          // gen-jet match (-1 => stochastic)
          int gidx = Jet_genJetIdx[iJ];
          if(gidx>=0 && gidx<(int)nGenJet){ gpt=GenJet_pt[gidx]; geta=GenJet_eta[gidx]; gphi=GenJet_phi[gidx]; }
          jerc_f_jer   = jerSmearFactor(Rjerc,"nom", jerc_pt_jec,Jet_eta[iJ],Jet_phi[iJ],Rho_fixedGridRhoFastjetAll,gpt,geta,gphi,event);
          jerc_f_jerUp = jerSmearFactor(Rjerc,"up",  jerc_pt_jec,Jet_eta[iJ],Jet_phi[iJ],Rho_fixedGridRhoFastjetAll,gpt,geta,gphi,event);
          jerc_f_jerDn = jerSmearFactor(Rjerc,"down",jerc_pt_jec,Jet_eta[iJ],Jet_phi[iJ],Rho_fixedGridRhoFastjetAll,gpt,geta,gphi,event);
        }
      }
      // (B) OVERWRITE the nominal jet 4-momentum so ALL downstream nominal quantities use JEC(+JER)
      double jerc_pt_nom = isData ? jerc_pt_jec : jerc_pt_jec*jerc_f_jer;
      if(useJerc && jerc_pt_nano>0.0){ Jet_m[iJ] *= (jerc_pt_nom/jerc_pt_nano); Jet_pt[iJ] = jerc_pt_nom; }
      // ==========================================================================================
      jets_pt.push_back(Jet_pt[iJ]); 
      jets_rawfactor.push_back(Jet_rawFactor[iJ]); // CG Jet Veto map
      jets_eta.push_back(Jet_eta[iJ]);
      jets_phi.push_back(Jet_phi[iJ]); 
      jets_m.push_back(Jet_m[iJ]); 
      jets_hflavor.push_back(Jet_hadronFlavour[iJ]); 
//      jets_csv.push_back(Jet_btagCSVV2[iJ]); 
//      jets_dcsvb.push_back(Jet_btagDeepB[iJ]); 
      // [merge] year-appropriate b-tag discriminant: 2024=UParTAK4B(v15), 2022/2023=DeepFlavB(v12)
      float jet_btag = (year=="2024"||year=="2025") ? Jet_btagUParTAK4B[iJ] : Jet_btagDeepFlavB[iJ];
      jet_btagupartak4b.push_back(jet_btag); // CG
//      jets_qgl.push_back(Jet_qgl[iJ]);
      jets_qvsg.push_back(Jet_btagPNetQvG[iJ]);
//      jets_dcsvc.push_back(Jet_btagDeepC[iJ]);
      jets_hem.push_back(hem_tf);

      sys_jets_pt_jerUp.push_back( useJerc ? jerc_pt_jec*jerc_f_jerUp : Jet_pt_jerUp[iJ] ); // [JERC] JER up (JES nominal)
      sys_jets_pt_jerDown.push_back( useJerc ? jerc_pt_jec*jerc_f_jerDn : Jet_pt_jerDown[iJ] ); // [JERC] JER down (JES nominal)
      jets_pt_jerUp.push_back(Jet_pt_jerUp[iJ]);
      jets_pt_jerDown.push_back(Jet_pt_jerDown[iJ]);

      bool jetid = true;
      if(year=="2016" && Jet_jetId[iJ]<3 ) jetid=false; // tight Id  #FIXME 230321: when we start using UL, it(3->2) must be changed!!  (ref: https://twiki.cern.ch/twiki/bin/view/CMSPublic/WorkBookNanoAOD#Jets)
      if((year=="2017"||year=="2018"||year=="UL2016_preVFP"||year=="UL2016"||year=="UL2017"||year=="UL2018") && Jet_jetId[iJ]<2 ) jetid=false; // tight Id
      if (year == "2022" || year == "2023")  // [v12] Run3Summer22/23 MC AND 22Sep2023 DATA are BOTH NanoAODv12 -> Jet_jetId recipe for both (data moved from v15 to v12/22Sep2023, which HAS Jet_jetId but NOT Jet_chMultiplicity)
      {
	    
	      bool jet_passes_tight_id = false;
	      float jet_eta_abs = std::abs(Jet_eta[iJ]);
	      if (jet_eta_abs <= 2.7) {jet_passes_tight_id = (Jet_jetId[iJ] & (1 << 1));}  // [JERC v12] recover tight ID from buggy Jet_jetId (bit 1)
	      else if (jet_eta_abs > 2.7 && jet_eta_abs <= 3.0) {jet_passes_tight_id = (Jet_jetId[iJ] & (1 << 1)) && (Jet_neHEF[iJ] < 0.99);}
	      else if (jet_eta_abs > 3.0) {jet_passes_tight_id = (Jet_jetId[iJ] & (1 << 1)) && (Jet_neEmEF[iJ] < 0.4);}

	      if (!jet_passes_tight_id) {jetid = false;}
	      // [veto] tightLepVeto for v12 (JERC minimal selection): tight + muEF<0.8 + chEmEF<0.8
	      bool jet_passes_tightlepveto_id = false;
	      if (jet_eta_abs <= 2.7) jet_passes_tightlepveto_id = jet_passes_tight_id && (Jet_muEF[iJ] < 0.8) && (Jet_chEmEF[iJ] < 0.8);
	      else                    jet_passes_tightlepveto_id = jet_passes_tight_id;

	      // [veto] jet veto map application (era-specific map already loaded for 2022/2023)
	      if (jetVetoMap != nullptr) {
	        if (Jet_pt[iJ] > 15.0 && jet_passes_tightlepveto_id && ((Jet_neEmEF[iJ] + Jet_chEmEF[iJ]) < 0.9)) {
	          if (jetVetoMap->evaluate({"jetvetomap", Jet_eta[iJ], Jet_phi[iJ]}) > 0.0) passEventJetVeto = false;
	        }
	      }
      }
      else if (year == "2024" || year == "2025") // [v15] variable-based JetIdTight (no Jet_jetId): 2024 is NanoAODv15 for BOTH data and MC // https://twiki.cern.ch/twiki/bin/view/CMS/JetID13p6TeV
      {
	      float jet_eta_abs = std::abs(Jet_eta[iJ]);
	      // 1. Jet_passJetIdTight
	      bool jet_passes_tight_id = false;
	      if (jet_eta_abs <= 2.6){jet_passes_tight_id = (Jet_neHEF[iJ] < 0.99) && (Jet_neEmEF[iJ] < 0.9) && (Jet_chMultiplicity[iJ] + Jet_neMultiplicity[iJ] > 1) && (Jet_chHEF[iJ] > 0.01) && (Jet_chMultiplicity[iJ] > 0);} 
	      else if (jet_eta_abs > 2.6 && jet_eta_abs <= 2.7){jet_passes_tight_id = (Jet_neHEF[iJ] < 0.90) && (Jet_neEmEF[iJ] < 0.99);}
	      else if (jet_eta_abs > 2.7 && jet_eta_abs <= 3.0){jet_passes_tight_id = (Jet_neHEF[iJ] < 0.99);}
	      else if (jet_eta_abs > 3.0){jet_passes_tight_id = (Jet_neMultiplicity[iJ] >= 2) && (Jet_neEmEF[iJ] < 0.4);}
		
	      // 2. Jet_passJetIdTightLepVeto (CG 20260501 Jet Veto Map : Uncommend to veto jets
	      bool jet_passes_tightlepveto_id = false;
	      if (jet_eta_abs <= 2.7){jet_passes_tightlepveto_id = jet_passes_tight_id && (Jet_muEF[iJ] < 0.8) && (Jet_chEmEF[iJ] < 0.8);}
	      else {jet_passes_tightlepveto_id = jet_passes_tight_id;}
						     
	      //if (jet_passes_tight_id){jetid = true;} // CG 260508 Original code
	      if (!jet_passes_tight_id){jetid = false;} 

	      // ================ CG 260501 Jet Veto Map ==================================
	      // https://cms-jerc.web.cern.ch/Recommendations/#jet-veto-maps "Jet Veto Maps"
	      // 3. Veto Map
	      if (jetVetoMap != nullptr) {
		      if (Jet_pt[iJ] > 15.0 && jet_passes_tightlepveto_id && ((Jet_neEmEF[iJ] + Jet_chEmEF[iJ]) < 0.9)) {
			      double veto_val = jetVetoMap->evaluate({"jetvetomap", Jet_eta[iJ], Jet_phi[iJ]});

			      if (veto_val > 0.0) {
				      passEventJetVeto = false;
			      }
		      }
	      }
	      // ========== CG 260501 Jet Veeto Map ========================================
      }


      jets_id.push_back(jetid);
      if(jetid) tot_njetid++;   // [jetsurv] count jets passing jet ID

      bool jetislep = false;
      jetislep = jetIsLepton(Jet_eta[iJ], Jet_phi[iJ], leps_eta, leps_phi);
      jets_islep.push_back(jetislep);
 
      //JEC systematics 
      if(0)
      {
        JetCorrector->setJetPt(Jet_pt[iJ]*(1-Jet_rawFactor[iJ]));
        JetCorrector->setJetEta(Jet_eta[iJ]);
        JetCorrector->setJetA(Jet_area[iJ]);
        JetCorrector->setRho(Rho_fixedGridRhoFastjetAll);
        //sys_jets_pt.push_back(JetCorrector->getCorrection()*Jet_pt[iJ]*(1-Jet_rawFactor[iJ]));
      } 

      /* [JERC] JecUnc(txt) disabled: JES now via correctionlib */ // JecUnc->setJetPt(Jet_pt[iJ]); // here you must use the CORRECTED jet pt
      // Contain Jet_eta within -5.4 ~ 5.4
      float Jet_eta_lessthan5p4 = Jet_eta[iJ];
      if(Jet_eta_lessthan5p4>5.4) Jet_eta_lessthan5p4=5.39; 
      if(Jet_eta_lessthan5p4<-5.4) Jet_eta_lessthan5p4=-5.39; 
      // [JERC] JecUnc->setJetEta(Jet_eta_lessthan5p4);
      float jec_unc = (float)jerc_jec_unc; // [JERC] JES Total unc from correctionlib (0 for data)
      sys_jets_pt_up.push_back(   jerc_pt_jec*(1.0+jec_unc)*jerc_f_jer ); // [JERC] JES up   (JER nominal) 
      sys_jets_pt_down.push_back( jerc_pt_jec*(1.0-jec_unc)*jerc_f_jer ); // [JERC] JES down (JER nominal) 

      // more jet selection
      if(abs(jets_eta.at(iJ))>2.4) continue;
      if(!jetid)               continue; 
      if(jetislep)             continue; 
      if(jets_hem.at(iJ))	continue;
      if(jets_rawfactor.at(iJ) > 0.9) continue;   // [rawfactor] uniform quality cut (nominal + systematics)

      // csv_cut: https://btv-wiki.docs.cern.ch/ScaleFactors/Run3Summer23/#ak4-b-tagging

      // deepCSV  cuts
      float csv_cut;
      if(year=="2016") csv_cut = 0.6321; 
      else if(year=="2017") csv_cut = 0.4941;
      else if(year=="2018") csv_cut = 0.4184;
      else if(year=="UL2016_preVFP") csv_cut = 0.6001;
      else if(year=="UL2016") csv_cut = 0.5847;
      else if(year=="UL2017") csv_cut = 0.4506;
      else if(year=="UL2018") csv_cut = 0.4168;
      else if(year=="2022") csv_cut = 0.3086;   // FIXME Run 3 (DeepCSV is no longer available from Run 3)
      else if(year=="2023") csv_cut = 0.2431; 
      else if(year=="2024" || year == "2025") csv_cut = 0.1272;
      
//cout<<iJ<<" , " << jets_pt.size()<<endl;
      // nominal 
      if(jets_pt.at(iJ)>30) // CG Jet Veto map  [rawfactor cut moved to selection chain above]
      {
        njets++;
        ht += Jet_pt[iJ];
        if(jet_btag>csv_cut) nbm++; 
        if(!isData)
	{ // Jet_btagUParTAK4B has -1 value, so getBtagWeight might not work
	  w_btag_dcsv            *= getBtagWeight(f_btef,calibreader, Jet_pt[iJ], Jet_eta[iJ], Jet_hadronFlavour[iJ], jet_btag, csv_cut, "central");
	  sys_bctag_uncor_up     *= getBtagWeight(f_btef,calibreader, Jet_pt[iJ], Jet_eta[iJ], Jet_hadronFlavour[iJ], jet_btag, csv_cut, "up_uncorrelated_hf");
	  sys_bctag_uncor_down   *= getBtagWeight(f_btef,calibreader, Jet_pt[iJ], Jet_eta[iJ], Jet_hadronFlavour[iJ], jet_btag, csv_cut, "down_uncorrelated_hf");
	  sys_bctag_cor_up       *= getBtagWeight(f_btef,calibreader, Jet_pt[iJ], Jet_eta[iJ], Jet_hadronFlavour[iJ], jet_btag, csv_cut, "up_correlated_hf");
	  sys_bctag_cor_down     *= getBtagWeight(f_btef,calibreader, Jet_pt[iJ], Jet_eta[iJ], Jet_hadronFlavour[iJ], jet_btag, csv_cut, "down_correlated_hf");
	  sys_udsgtag_uncor_up   *= getBtagWeight(f_btef,calibreader, Jet_pt[iJ], Jet_eta[iJ], Jet_hadronFlavour[iJ], jet_btag, csv_cut, "up_uncorrelated_lf");
	  sys_udsgtag_uncor_down *= getBtagWeight(f_btef,calibreader, Jet_pt[iJ], Jet_eta[iJ], Jet_hadronFlavour[iJ], jet_btag, csv_cut, "down_uncorrelated_lf");
	  sys_udsgtag_cor_up     *= getBtagWeight(f_btef,calibreader, Jet_pt[iJ], Jet_eta[iJ], Jet_hadronFlavour[iJ], jet_btag, csv_cut, "up_correlated_lf");
	  sys_udsgtag_cor_down   *= getBtagWeight(f_btef,calibreader, Jet_pt[iJ], Jet_eta[iJ], Jet_hadronFlavour[iJ], jet_btag, csv_cut, "down_correlated_lf");
	}
      }
      //      cout<<w_btag_dcsv<<endl;
      // jec syst up 
      if(sys_jets_pt_up.at(iJ)>30)
      {
        sys_njets_up++;
        sys_ht_up += sys_jets_pt_up.at(iJ);
        if(jet_btag>csv_cut) sys_nbm_up++;
      }
      // jec syst down 
      if(sys_jets_pt_down.at(iJ)>30)
      {
        sys_njets_down++;
        sys_ht_down += sys_jets_pt_down.at(iJ);
        if(jet_btag>csv_cut) sys_nbm_down++;
      }

      // jer syst up
      if(sys_jets_pt_jerUp.at(iJ)>30){
	sys_njets_jerUp++;
	sys_ht_jerUp += sys_jets_pt_jerUp.at(iJ);
        if(jet_btag>csv_cut) sys_nbm_jerUp++;
      }
      // jer syst down
      if(sys_jets_pt_jerDown.at(iJ)>30){
	sys_njets_jerDown++;
	sys_ht_jerDown += sys_jets_pt_jerDown.at(iJ);
        if(jet_btag>csv_cut) sys_nbm_jerDown++;
      }
    }
    
    // [jetsurv] selected njets this event (tot_nJet is counted raw, right after GetEntry)
    tot_njets += njets;

    // ============= CG 260501 Jet Veto Map ==================================
    if (!passEventJetVeto) {
        continue;
    }
    // ============= CG 260501 Jet Veto Map ==================================

    // weight systematics 
    // 1. renorm/factorization scales
    // Float_t LHE scale variation weights (w_var / w_nominal); 
    // [0] is mur=0.5 muf=0.5 ; 
    // [1] is mur=0.5 muf=1 ; 
    // [2] is mur=0.5 muf=2 ; 
    // [3] is mur=1 muf=0.5 ; 
    // [4] is mur=1 muf=1 ; 
    // [5] is mur=1 muf=2 ; 
    // [6] is mur=2 muf=0.5 ; 
    // [7] is mur=2 muf=1 ; 
    // [8] is mur=2 muf=2 *
    // 2 is up, 0.5 is down

    // These samples have a different definition of LHEScaleWeight compared to other samples
    if(samplename.Contains("ST_s-channel_4f_hadronicDecays_") || samplename.Contains("TTJets_TuneCP5_")) {
      sys_mur.push_back(LHEScaleWeight[6]);
      sys_mur.push_back(LHEScaleWeight[1]);	
      sys_muf.push_back(LHEScaleWeight[4]);
      sys_muf.push_back(LHEScaleWeight[3]);
      sys_murf.push_back(LHEScaleWeight[7]);
      sys_murf.push_back(LHEScaleWeight[0]);
    }
    // These samples do not have a branch \"LHEScaleWeight\"
    // Systs. for mur/muf/murf in these samples are obtained using make_other_mu_syst.cxx in RPV analysis code
    else if(samplename.Contains("WW_TuneCP5_13TeV-pythia8") || samplename.Contains("WZ_TuneCP5_13TeV-pythia8") || samplename.Contains("ZZ_TuneCP5_13TeV-pythia8")) {
      sys_mur.push_back(1);
      sys_mur.push_back(1);	
      sys_muf.push_back(1);
      sys_muf.push_back(1);
      sys_murf.push_back(1);
      sys_murf.push_back(1);
    }
    else {
      sys_mur.push_back(LHEScaleWeight[7]);
      sys_mur.push_back(LHEScaleWeight[1]);	
      sys_muf.push_back(LHEScaleWeight[5]);
      sys_muf.push_back(LHEScaleWeight[3]);
      sys_murf.push_back(LHEScaleWeight[8]);
      sys_murf.push_back(LHEScaleWeight[0]);
    }


    for(int iGen = 0; iGen < nGenPart; iGen++)
    {
      gen_pt.push_back(GenPart_pt[iGen]);
      gen_eta.push_back(GenPart_eta[iGen]);
      gen_phi.push_back(GenPart_phi[iGen]);
      gen_m.push_back(GenPart_mass[iGen]);
      gen_pdgId.push_back(GenPart_pdgId[iGen]);
      gen_PartIdxMother.push_back(GenPart_genPartIdxMother[iGen]);
      gen_status.push_back(GenPart_status[iGen]);
      gen_statusFlags.push_back(GenPart_statusFlags[iGen]);
      ngen++;
    }

    // 
    // Fatjet reconstruction 
    // 

    // ---------------------------------------
    //          Block 1 
    // ---------------------------------------

    // Loop over R=0.5 jets, form into PseudoJets vector
    vector<fastjet::PseudoJet> input_particles; input_particles.clear();
    double FatjetConstituent_px_tmp, FatjetConstituent_py_tmp, FatjetConstituent_pz_tmp, FatjetConstituent_energy_tmp;

    for(int iJ = 0; iJ < jets_pt.size(); iJ++) { 

      TLorentzVector JetLV; 
      JetLV.SetPtEtaPhiM(jets_pt.at(iJ), jets_eta.at(iJ), jets_phi.at(iJ), jets_m.at(iJ));

      // jet selection
      if(jets_pt.at(iJ)<30)           continue;
      if(abs(jets_eta.at(iJ))>2.4)    continue;
      if(jets_id.at(iJ)==false)       continue;
      if(jets_hem.at(iJ)) continue;                    // jetislep is not applied in order to cluster MJ with lepton
      if(jets_rawfactor.at(iJ) > 0.9) continue;      // [rawfactor] uncomment for full nominal/MJ consistency (currently OFF)

      input_particles.push_back(fastjet::PseudoJet(JetLV.Px(), JetLV.Py(), JetLV.Pz(), JetLV.E()));
      h2->Fill(JetLV.Eta(), JetLV.Phi(), JetLV.E());
    }


    // ---------------------------------------
    //          Block 2 
    // ---------------------------------------

    //
    // Run Fastjet to reconstuct jets 
    //

    // RH create an object that represents your choice of jet algorithm and 
    // the associated parameters
    fastjet::Strategy strategy = fastjet::Best;
    fastjet::RecombinationScheme recomb_scheme = fastjet::E_scheme;
    fastjet::JetDefinition jet_def(fastjet::antikt_algorithm, Rparam, recomb_scheme, strategy);

    // run the jet clustering with the above jet definition
    fastjet::ClusterSequence clust_seq(input_particles, jet_def);

    // ---------------------------------------
    //          Block 3 
    // ---------------------------------------

    // 
    // Get p4 of the reconstructed jets  
    //
    //RH
    double ptmin = 0.0; // could use 3.0 here, instead of applying later 
    vector<fastjet::PseudoJet> inclusive_jets; inclusive_jets.clear();
    inclusive_jets = clust_seq.inclusive_jets(ptmin);
    //Sort by pt
    vector<fastjet::PseudoJet> sorted_jets; sorted_jets.clear();
    sorted_jets = sorted_by_pt(inclusive_jets);
    //fill fastjet output into vectors, continue as original code
    for(int isortjets = 0; isortjets< (int)sorted_jets.size(); isortjets++){
      //store only if pt >3 GeV to match CMS jets
      if(TMath::Sqrt( sorted_jets[isortjets].px()*sorted_jets[isortjets].px()
            +sorted_jets[isortjets].py()*sorted_jets[isortjets].py())>(DEBUG?0:3)) {
//        toptag_md_ttvsqcd.push_back(FatJet_deepTagMD_TvsQCD[isortjets]);
//        toptag_ttvsqcd.push_back(FatJet_deepTag_TvsQCD[isortjets]);
	toptag_ttvsqcd.push_back(FatJet_particleNetWithMass_TvsQCD[isortjets]); // CG
        fjets_pt.push_back(sorted_jets[isortjets].pt());
        fjets_eta.push_back(sorted_jets[isortjets].eta());
        fjets_m.push_back(sorted_jets[isortjets].m());
        fjets_phi.push_back( sorted_jets[isortjets].phi()<TMath::Pi()?sorted_jets[isortjets].phi():sorted_jets[isortjets].phi()-2*TMath::Pi()); 
        fjets_nconst.push_back(sorted_jets[isortjets].constituents().size()); 
        mj12 += sorted_jets[isortjets].m();

        //
        // Link the constituents of fatjet
        //
        // Loop over constituents of a given fatjet and the jet_AK5PF branches 
        // and store the indices of matching jet_AK5PF.
        // Mathing is done based on px, py, pz and energy 
        // requiring each of them is as close as 0.01
        //

        //                vector<int> vec_constituentsindex;
        //                vec_constituentsindex.clear();
        //                vector<fastjet::PseudoJet> constituents = sorted_jets[isortjets].constituents();
        //                for(int iconstituent = 0; iconstituent < (int)constituents.size(); iconstituent++) { 
        //                    for(int ijet = 0; ijet < (int)FatjetConstituent_px_->size(); ijet++) { 
        //                        FatjetConstituent_px_tmp = FatjetConstituent_px_->at(ijet);
        //                        FatjetConstituent_py_tmp = FatjetConstituent_py_->at(ijet);
        //                        FatjetConstituent_pz_tmp = FatjetConstituent_pz_->at(ijet);
        //                        FatjetConstituent_energy_tmp = FatjetConstituent_energy_->at(ijet);
        //
        //                        if(TMath::Sqrt( FatjetConstituent_px_tmp*FatjetConstituent_px_tmp
        //                                    +FatjetConstituent_py_tmp*FatjetConstituent_py_tmp) < 30) continue;
        //                        if( TMath::Abs(FatjetConstituent_px_tmp - constituents[iconstituent].px())<0.01  
        //                                &&TMath::Abs(FatjetConstituent_py_tmp - constituents[iconstituent].py())<0.01 
        //                                &&TMath::Abs(FatjetConstituent_pz_tmp - constituents[iconstituent].pz())<0.01 
        //                                &&TMath::Abs(FatjetConstituent_energy_tmp - constituents[iconstituent].E())<0.01) { 
        //                            if(DEBUG) cout << "Constituent Index : " << ijet << endl;
        //                            vec_constituentsindex.push_back(ijet);
        //                        }
        //                    }
        //                } //for(int iconstituent = 0; iconstituent < (int)constituent->size(); iconstituent++)
        //                Fatjet_ConstituentIndex->push_back(vec_constituentsindex);
        //                
        // DEBUGGING
        if(DEBUG) {
          cout << event << " " 
            << TMath::Sqrt( sorted_jets[isortjets].px()*sorted_jets[isortjets].px()
                +sorted_jets[isortjets].py()*sorted_jets[isortjets].py()) << " " 
            << sorted_jets[isortjets].eta() << " " 
            << (sorted_jets[isortjets].phi()<TMath::Pi() ? sorted_jets[isortjets].phi() : (sorted_jets[isortjets].phi()-2*TMath::Pi())) << " "  
            << endl; 
        }
      }

//    if(sys_jets_pt_up[isortjets]<0 || sys_jets_pt_up[isortjets]>1000000) {
//      cout << "--------------------------------------------------------------------------" << endl;
//      cout << "--------------------------------------------------------------------------" << endl;
//      cout << "sys_jets_pt_up["<<isortjets<<"]: "<<sys_jets_pt_up[isortjets] << endl;
//      cout << "sys_jets_pt_down["<<isortjets<<"]: "<<sys_jets_pt_down[isortjets] << endl;
//      cout << "sys_jets_pt_jerUp["<<isortjets<<"]: "<<sys_jets_pt_jerUp[isortjets] << endl;
//      cout << "sys_jets_pt_jerDown["<<isortjets<<"]: "<<sys_jets_pt_jerDown[isortjets] << endl;
//      cout << "--------------------------------------------------------------------------" << endl;
//      cout << "--------------------------------------------------------------------------" << endl;
//    }

    } 

		//
		// systematics 
		//

    if(!isData){
		// JEC systematics (fill only for MC)
    sys_mj12_up   =  getMJ(sys_jets_pt_up, jets_eta, jets_phi, jets_m, jets_id, jets_hem, jets_rawfactor);
    sys_mj12_down =  getMJ(sys_jets_pt_down, jets_eta, jets_phi, jets_m, jets_id, jets_hem, jets_rawfactor);

    sys_mj12_jerUp   =  getMJ(sys_jets_pt_jerUp, jets_eta, jets_phi, jets_m, jets_id, jets_hem, jets_rawfactor);
    sys_mj12_jerDown =  getMJ(sys_jets_pt_jerDown, jets_eta, jets_phi, jets_m, jets_id, jets_hem, jets_rawfactor);


    // fill jec syst branches: vec.at(0) is up and vec.at(1) is down 
    // fill jer syst branches: vec.at(2) is up and vec.at(3) is down
    sys_njets.push_back(sys_njets_up);	sys_njets.push_back(sys_njets_down);	
    sys_njets.push_back(sys_njets_jerUp); sys_njets.push_back(sys_njets_jerDown);	
    sys_nbm.push_back(sys_nbm_up);	sys_nbm.push_back(sys_nbm_down);	
    sys_nbm.push_back(sys_nbm_jerUp);	sys_nbm.push_back(sys_nbm_jerDown);	
    sys_ht.push_back(sys_ht_up);	sys_ht.push_back(sys_ht_down);	
    sys_ht.push_back(sys_ht_jerUp);	sys_ht.push_back(sys_ht_jerDown);	
    sys_mj12.push_back(sys_mj12_up);	sys_mj12.push_back(sys_mj12_down);	
    sys_mj12.push_back(sys_mj12_jerUp);	sys_mj12.push_back(sys_mj12_jerDown);	

    // btagging
    sys_bctag_uncor.push_back(sys_bctag_uncor_up);	sys_bctag_uncor.push_back(sys_bctag_uncor_down);	
    sys_bctag_cor.push_back(sys_bctag_cor_up);	        sys_bctag_cor.push_back(sys_bctag_cor_down);	
    sys_udsgtag_uncor.push_back(sys_udsgtag_uncor_up);	sys_udsgtag_uncor.push_back(sys_udsgtag_uncor_down);	
    sys_udsgtag_cor.push_back(sys_udsgtag_cor_up);	sys_udsgtag_cor.push_back(sys_udsgtag_cor_down);	
    }

    if(!isData){
      // Since UL samples use CP5 tune, there is no need for ISR systematics
      int nisr_(0);
      TLorentzVector JetLV_, GenLV_; 
      for(size_t ijet(0); ijet<jets_pt.size(); ijet++){
        bool matched_ = false;
        if(jets_pt.at(ijet)<30) continue;
        if(abs(jets_eta.at(ijet))>2.4) continue;
        if(jets_id.at(ijet)==0) continue;
        if(jets_islep.at(ijet)==1) continue;
	if(jets_hem.at(ijet)==1) continue;

        JetLV_.SetPtEtaPhiM(jets_pt.at(ijet), jets_eta.at(ijet), jets_phi.at(ijet), jets_m.at(ijet));

        for(size_t imc(0); imc < gen_pt.size(); imc++){
          if((gen_PartIdxMother.at(imc))==-1) continue;
          int momid = abs(gen_pdgId.at(gen_PartIdxMother.at(imc)));
 
          if(!((gen_statusFlags.at(imc)>>7)&1) || abs(gen_pdgId.at(imc))>5) continue;
 
          if(!(momid==6 || momid==23 || momid==24 || momid==25 || momid>1e6)) continue;//6: top, 23: Z boson, 24: W boson, 25: Higgs, 1e6<: SUSY particle ---> matching condition is final state Jets.
          GenLV_.SetPtEtaPhiM(gen_pt.at(imc), gen_eta.at(imc), gen_phi.at(imc), gen_m.at(imc));
          float dR = JetLV_.DeltaR(GenLV_);//dR=sqrt(dphi^2+deta^2)
          if(dR<0.3){
            matched_ = true;
            matched = matched_;
          }
        }
        if(matched_==false) nisr_++;//--> not matched with final state.
      }

      TLorentzVector jets_1, jets_2;
      for(size_t imc(0); imc<gen_pt.size(); imc++){
        //cout<<"gen_idxMother: "<<gen_PartIdxMother.at(imc)<<endl;
        if((gen_PartIdxMother.at(imc))==-1) continue;
        int momid = abs(gen_pdgId.at(gen_PartIdxMother.at(imc)));

        if(!((momid >= 1000022 && momid <= 1000025) || momid==1000035 || momid==1000037)) continue; //neutralino
        if(!(abs(gen_pdgId.at(imc))==3 || abs(gen_pdgId.at(imc))==5 || abs(gen_pdgId.at(imc))==6)) continue;//tbs
        jets_1.SetPtEtaPhiM(gen_pt.at(imc), gen_eta.at(imc), gen_phi.at(imc), gen_m.at(imc));

        for(size_t igen(0); igen<gen_pt.size(); igen++){
	  jets_2.SetPtEtaPhiM(gen_pt.at(igen), gen_eta.at(igen), gen_phi.at(igen), gen_m.at(igen));
	  if(jets_1!=jets_2) llp_dR=jets_1.DeltaR(jets_2);
	  //cout<<"deltaR: "<<llp_dR<<endl;
        }
      }

      if(nisr_==0)       isr_wgt = 1.; 
      else if(nisr_==1)  isr_wgt = 0.920; 
      else if(nisr_==2)  isr_wgt = 0.821; 
      else if(nisr_==3)  isr_wgt = 0.715; 
      else if(nisr_==4)  isr_wgt = 0.662; 
      else if(nisr_==5)  isr_wgt = 0.561; 
      else if(nisr_>=6)  isr_wgt = 0.511; 

      //w_isr = isr_wgt*isr_norm;
      if(year=="2016"){
        w_isr = isr_wgt;
        sys_isr.push_back(w_isr+((1-w_isr)/2));
        sys_isr.push_back(w_isr-((1-w_isr)/2));
      }
      if(year=="2017"||year=="2018"||year=="UL2016_preVFP"||year=="UL2016"||year=="UL2017"||year=="UL2018"||year=="2022"||year=="2023"||year=="2024"||year=="2025"){
        // Since UL samples use CP5 tune, there is no need for ISR systematics
        w_isr = 1;
        sys_isr.push_back(+0);
        sys_isr.push_back(-0);
        /*    // Now, Tune version of signal sample is CP5 (241029).
        if(inputfile.Contains("SMS-T1tbs_RPV")){     // Tune version of signal sample is CP2. ISR corrections derived for samples with TuneCP2 are similar to the ones for 2016-TuneCUETP8M1. So it is recommended to use 2016 corrections.
          w_isr = isr_wgt;
          sys_isr.push_back(w_isr+((1-w_isr)/2));
          sys_isr.push_back(w_isr-((1-w_isr)/2));
        }
        else{
	  w_isr = 1;
          sys_isr.push_back(+0);
          sys_isr.push_back(-0);
        }
        */

      }
      nisr = nisr_;
    }

    if(!isData){
      for(int imc(0); imc<ngen; imc++){
        if(gen_PartIdxMother.at(imc)==-1) continue;//exclude incoming particle
  	int momid = abs(gen_pdgId.at(gen_PartIdxMother.at(imc)));
  	int momstat = gen_status.at(gen_PartIdxMother.at(imc));
  	int genId = abs(gen_pdgId.at(imc));
  
  	if(gen_PartIdxMother.at(imc)!=0 && (momstat<=21 || momstat>=29) && momid!=4 && momid!=5){ // momid 4 and 5 is come from hard process
  	  if(momid==21 && (genId==5 || genId==4)){
  	    fromGS = true;//gluon split to b quark
  	  }
        }
      }
    }

    // 
    // weights 
    //
    if(!isData)
    {
      //w_btag_csv = btagWeight_CSVV2;
      w_btag_csv = 1; //CG
      w_lumi     = xsec*genWeight/sumWeights;//getXsec(samplename)*genWeight/sumWeights; // cross section in fb
      w_pu       = getPUweight(f_pu_weight, year, ntrupv_mean, 0); // syst=-1 0 1 (down nominal up)
      sys_pu.push_back(getPUweight(f_pu_weight, year, ntrupv_mean, 1));
      sys_pu.push_back(getPUweight(f_pu_weight, year, ntrupv_mean, -1));
//      w_pu       = getPUweight(samplename, year, ntrupv_mean, 0); // syst=-1 0 1 (down nominal up)
//      sys_pu.push_back(getPUweight(samplename, year, ntrupv_mean, 1));
//      sys_pu.push_back(getPUweight(samplename, year, ntrupv_mean, -1));
    }

    if(inputfile.Contains("TTto")){ // Now, Tune version of signal sample is CP5 (241029). 
//    if(inputfile.Contains("SMS-T1tbs_RPV") || inputfile.Contains("TTJets_")){  //FIXME Why it includes "TTJets"? -> Cuz in PL, TTbar and Signal samples are only needed to be applied ISR correction
      if(year=="2016" || year=="2017" || year=="UL2016_preVFP"||year=="UL2016"||year=="UL2017") weight = w_btag_dcsv * w_lumi * w_pu * w_isr * l1pre_nom * w_lep;
      else if(year=="2022"||year=="2023"||year=="2024"||year=="2025") weight = w_lumi; // CG 250917 (for validation); [nominal] 2022 잠정 w_lumi
      else weight = w_btag_dcsv * w_lumi * w_pu * w_isr * w_lep;
    }
    else {
      if(year=="2016" || year=="2017"||year=="UL2016_preVFP"||year=="UL2016"||year=="UL2017") weight = w_btag_dcsv * w_lumi * w_pu * l1pre_nom * w_lep;
      else if(year=="2022"||year=="2023"||year=="2024"||year=="2025") weight = w_lumi; // CG 250917 (for validation); [nominal] 2022 잠정 w_lumi
      else weight = w_btag_dcsv * w_lumi * w_pu * w_lep;
      w_isr = 1;
    }
    if(isData) 
    {
      w_btag_csv  = 1;
      w_btag_dcsv = 1;
      w_lumi      = 1;
      w_pu        = 1;
      weight = 1;
    }

    // filters and triggers 
    //https://twiki.cern.ch/twiki/bin/viewauth/CMS/MissingETOptionalFiltersRun2
    if(year=="2016")
    {
      pass = Flag_goodVertices*
        Flag_globalSuperTightHalo2016Filter*
        Flag_HBHENoiseFilter*
        Flag_HBHENoiseIsoFilter*
        Flag_EcalDeadCellTriggerPrimitiveFilter*
        Flag_BadPFMuonFilter;

      // triggers 
      trig_ht900  = HLT_PFHT900;
      trig_jet450 = HLT_PFJet450;
    } 
    else if(year=="2017"||year=="2018")
    {
      pass = Flag_goodVertices*
        Flag_globalSuperTightHalo2016Filter*
        Flag_HBHENoiseFilter*
        Flag_HBHENoiseIsoFilter*
        Flag_EcalDeadCellTriggerPrimitiveFilter*
        Flag_BadPFMuonFilter*
        Flag_eeBadScFilter;
        
      // triggers 
      trig_ht1050 = HLT_PFHT1050;
    }
    else if(year=="UL2016_preVFP"||year=="UL2016")
    {
      pass = Flag_goodVertices*
        Flag_globalSuperTightHalo2016Filter*
        Flag_HBHENoiseFilter*
        Flag_HBHENoiseIsoFilter*
        Flag_EcalDeadCellTriggerPrimitiveFilter*
        Flag_BadPFMuonFilter*
	Flag_BadPFMuonDzFilter*
	Flag_eeBadScFilter;

      // triggers
      trig_ht900  = HLT_PFHT900;
      trig_jet450 = HLT_PFJet450;
    }
    else if(year=="UL2017"||year=="UL2018")
    {
      pass = Flag_goodVertices*
        Flag_globalSuperTightHalo2016Filter*
        Flag_HBHENoiseFilter*
        Flag_HBHENoiseIsoFilter*
        Flag_EcalDeadCellTriggerPrimitiveFilter*
        Flag_BadPFMuonFilter*
        Flag_BadPFMuonDzFilter*
        Flag_eeBadScFilter*
        Flag_ecalBadCalibFilter;

      // triggers
      trig_ht1050 = HLT_PFHT1050;
    }

    else if(year=="2022"||year=="2023")  // ref: https://twiki.cern.ch/twiki/bin/viewauth/CMS/MissingETOptionalFiltersRun2#Run_3_2022_and_2023_data_and_MC
					 // FIXME Flag_ecalBadCalibFilter is optional.
    {
      pass = Flag_goodVertices*
        Flag_globalSuperTightHalo2016Filter*
	Flag_EcalDeadCellTriggerPrimitiveFilter*
	Flag_BadPFMuonFilter*
	Flag_BadPFMuonDzFilter*
	Flag_hfNoisyHitsFilter*
	Flag_eeBadScFilter*
	Flag_ecalBadCalibFilter;

      // triggers
      trig_ht1050 = HLT_PFHT1050;
    }

    else if(year=="2024"||year=="2025")
    {
      pass = Flag_goodVertices*
        Flag_globalSuperTightHalo2016Filter*
	Flag_EcalDeadCellTriggerPrimitiveFilter*
	Flag_BadPFMuonFilter*
	Flag_BadPFMuonDzFilter*
	Flag_hfNoisyHitsFilter*
	Flag_eeBadScFilter*
	Flag_ecalBadCalibFilter;

      // triggers
      trig_ht1050 = HLT_PFHT1050;
    }

    trig_isomu24  = HLT_IsoMu24;
    trig_isomu27  = HLT_IsoMu27;
    pass_hbheiso = Flag_HBHENoiseIsoFilter;

      // weight
    gen_weight = genWeight;

   
    // Fill the branches 
    babyTree_->Fill(); // Fill all events

    // 
    // Draw a lego plot (eta, phi) 
    //
    if(DEBUG) {
      TCanvas *c = new TCanvas();
      c->cd(1);
      h2->Draw("colz");
      h2->SetTitle(Form("run=%i lumi=%i event=%llu R=%.1f", run, ls, event, Rparam));
      h2->SetMaximum(50); 
      h2->SetStats(0); 
      h2->SetXTitle("#eta"); 
      h2->SetYTitle("#phi"); 

      //Draw circles around jets
      TEllipse *cone[fjets_eta.size()]; 
      for(int imc=0; imc<(int)fjets_eta.size(); imc++){
        cone[imc] = new TEllipse(fjets_eta.at(imc), fjets_phi.at(imc), Rparam, Rparam);
        cone[imc]->SetFillStyle(3003);
        cone[imc]->SetFillColor(kYellow);
        cone[imc]->Draw();
      }

      c->SaveAs(Form("EtaPhiViewPFCand_Run%i_Lumi%i_Event%llu_R%.1f.pdf", 
            run, ls, event, Rparam));
      h2->Reset(); 
      for(int imc=0; imc<(int)fjets_eta.size(); imc++) delete cone[imc];
      delete c;
    } 
//if(ievt>=400000)cout<<event<<": !!!"<<endl;//FIXME
//  cout << "ievt: " << ievt << endl;
  }// event loop termination

  // [jetsurv] per-file jet counts; ratio uses original NanoAOD nJet as denominator
  double js_inv = (tot_nJet>0) ? 100.0/(double)tot_nJet : 0.0;
  cout << " NanoAOD Jets: "   << tot_nJet   << endl;
  cout << " processed jets: " << tot_njets  << " (" << tot_njets *js_inv << "%)" << endl;
  cout << " jets_id==1: "     << tot_njetid << " (" << tot_njetid*js_inv << "%)" << endl;


  //
  // Write the baby file 
  //
  if(!DEBUG)
  {
    babyFile_->cd();
    babyTree_->Write();
    babyFile_->Close();
  }

  // update the tree and close file
  f->Close();
  muonSF->Close();
  electronSF->Close();


  //
  // cleanup
  //
  delete f_btef;
  delete electronSF;
  delete muonSF;
  delete f_pu_weight;
//  delete h2;

  // copy output file to outputdir (cp/rm run silently; [OUT] their cout prints removed)
  gSystem->Exec(Form("cp /data3/trigeff_test/Running/%s %s", outputfile.Data(), outputdir.Data()));  // for KoreaUniv server
  gSystem->Exec(Form("rm /data3/trigeff_test/Running/%s", outputfile.Data()));

//  delete babyTree_;
//  delete babyFile_;
  delete f;
  cout << "process_nano2024 function is done" << endl;
  // [OUT] closing separator (matches the opening one before "processing file")
  cout << "========================================================================\n" << endl;
}









# ifndef __CINT__  // the following code will be invisible for the interpreter
int main(int argc, char **argv)
{
  // [OUT] silence ROOT's harmless "no dictionary for class edm::*" warnings (errors still shown)
  gErrorIgnoreLevel = kError;

  int nthreads = 16;
//  ROOT::EnableImplicitMT(nthreads);
  bool useCondor = false;
  TString inputdir, outputdir, process, list_processed, year; 
  
  if(argc<6)
  {
    cout << " Please provide proper arguments" << endl;
    cout << "" << endl;
    cout << "   ./process_nano2024.exe [input dir] [output dir] [process] [list of processed files] [year]" << endl; 
    cout << "   year:   [PreLegacy] 2016, 2017, 2018   [UltraLegacy] UL2016_preVFP, UL2016, UL2017, UL2018    [Run3] 2022 2023 2024" << endl;
    cout << "" << endl;
    return 0;
  }
  else 
  {
    inputdir    	= argv[1];
    outputdir   	= argv[2];
    process     	= argv[3];
    list_processed    	= argv[4];
    year		= argv[5];

    
    cout << "-----------------------------------------------------------------------" << endl;
    cout << " input   dir                  : " << inputdir << endl;
    cout << " output  dir                  : " << outputdir << endl;
    cout << " process                      : " << process << endl;
    cout << " list of processed files      : " << list_processed << endl;
    cout << " year      : " << year << endl;
    cout << "-----------------------------------------------------------------------" << endl;
  }

  // is this data?
  bool isData = false;
  if(inputdir.Contains("Run201") || process.Contains("Run201"))          isData = true;
  if(inputdir.Contains("Run202") || process.Contains("Run202"))          isData = true;
  if(inputdir.Contains("JetHT") || process.Contains("JetHT"))            isData = true;
  if(inputdir.Contains("JetMET") || process.Contains("JetMET"))            isData = true;
  if(inputdir.Contains("SingleMuon") || process.Contains("SingleMuon"))  isData = true;
 
  // year
//  int year    = 0;
//  if(inputdir.Contains("RunIISummer16")) year = 2016;
//  else if(inputdir.Contains("RunIIFall17")) year = 2017;
//  else if(inputdir.Contains("RunIIAutumn18")) year = 2018;
//  if(inputdir.Contains("Run2016")) year = 2016;
//  else if(inputdir.Contains("Run2017")) year = 2017;
//  else if(inputdir.Contains("Run2018")) year = 2018;
  cout << " year: " << year << endl;
  
  // JECs
  if(0)
  {
    JetCorrectorParameters *L1JetPar;
    JetCorrectorParameters *L2JetPar;
    JetCorrectorParameters *L3JetPar;
    JetCorrectorParameters *ResJetPar;

    if(year=="2016"){
      L1JetPar  = new JetCorrectorParameters("data/prelegacy/jec/Summer16_07Aug2017_V11_MC_L1FastJet_AK4PFchs.txt","");
      L2JetPar  = new JetCorrectorParameters("data/prelegacy/jec/Summer16_07Aug2017_V11_MC_L2Relative_AK4PFchs.txt");
      L3JetPar  = new JetCorrectorParameters("data/prelegacy/jec/Summer16_07Aug2017_V11_MC_L3Absolute_AK4PFchs.txt");
      ResJetPar = new JetCorrectorParameters("data/prelegacy/jec/Summer16_07Aug2017_V11_MC_L2L3Residual_AK4PFchs.txt");
    }
    else if(year=="2017"){
      L1JetPar  = new JetCorrectorParameters("data/prelegacy/jec/Fall17_17Nov2017_V32_MC_L1FastJet_AK4PFchs.txt","");
      L2JetPar  = new JetCorrectorParameters("data/prelegacy/jec/Fall17_17Nov2017_V32_MC_L2Relative_AK4PFchs.txt","");
      L3JetPar  = new JetCorrectorParameters("data/prelegacy/jec/Fall17_17Nov2017_V32_MC_L3Absolute_AK4PFchs.txt","");
      ResJetPar = new JetCorrectorParameters("data/prelegacy/jec/Fall17_17Nov2017_V32_MC_L2L3Residual_AK4PFchs.txt","");
    }
    else if(year=="2018"){
      //L1JetPar  = new JetCorrectorParameters("data/prelegacy/jec/Autumn18_V8_MC_L1FastJet_AK4PFchs.txt","");
      //L2JetPar  = new JetCorrectorParameters("data/prelegacy/jec/Autumn18_V8_MC_L2Relative_AK4PFchs.txt","");
      //L3JetPar  = new JetCorrectorParameters("data/prelegacy/jec/Autumn18_V8_MC_L3Absolute_AK4PFchs.txt","");
      //ResJetPar = new JetCorrectorParameters("data/prelegacy/jec/Autumn18_V8_MC_L2L3Residual_AK4PFchs.txt","");
      L1JetPar  = new JetCorrectorParameters("data/prelegacy/jec/Autumn18_V19_MC_L1FastJet_AK4PFchs.txt","");
      L2JetPar  = new JetCorrectorParameters("data/prelegacy/jec/Autumn18_V19_MC_L2Relative_AK4PFchs.txt","");
      L3JetPar  = new JetCorrectorParameters("data/prelegacy/jec/Autumn18_V19_MC_L3Absolute_AK4PFchs.txt","");
      ResJetPar = new JetCorrectorParameters("data/prelegacy/jec/Autumn18_V19_MC_L2L3Residual_AK4PFchs.txt","");
    }
    else if(year=="UL2016_preVFP"){
      L1JetPar  = new JetCorrectorParameters("data/ultralegacy/jec/Summer19UL16APV_V7_MC_L1FastJet_AK4PFchs.txt","");   // We can use Summer19 instead of Summer20. (ref: https://cms-talk.web.cern.ch/t/recommended-jec-jer-for-summer20ul-and-fastsim/1395)
      L2JetPar  = new JetCorrectorParameters("data/ultralegacy/jec/Summer19UL16APV_V7_MC_L2Relative_AK4PFchs.txt","");
      L3JetPar  = new JetCorrectorParameters("data/ultralegacy/jec/Summer19UL16APV_V7_MC_L3Absolute_AK4PFchs.txt","");
      ResJetPar = new JetCorrectorParameters("data/ultralegacy/jec/Summer19UL16APV_V7_MC_L2L3Residual_AK4PFchs.txt","");
    }
    else if(year=="UL2016"){
      L1JetPar  = new JetCorrectorParameters("data/ultralegacy/jec/Summer19UL16_V7_MC_L1FastJet_AK4PFchs.txt","");
      L2JetPar  = new JetCorrectorParameters("data/ultralegacy/jec/Summer19UL16_V7_MC_L2Relative_AK4PFchs.txt","");
      L3JetPar  = new JetCorrectorParameters("data/ultralegacy/jec/Summer19UL16_V7_MC_L3Absolute_AK4PFchs.txt","");
      ResJetPar = new JetCorrectorParameters("data/ultralegacy/jec/Summer19UL16_V7_MC_L2L3Residual_AK4PFchs.txt","");
    }
    else if(year=="UL2017"){
      L1JetPar  = new JetCorrectorParameters("data/ultralegacy/jec/Summer19UL17_V5_MC_L1FastJet_AK4PFchs.txt","");
      L2JetPar  = new JetCorrectorParameters("data/ultralegacy/jec/Summer19UL17_V5_MC_L2Relative_AK4PFchs.txt","");
      L3JetPar  = new JetCorrectorParameters("data/ultralegacy/jec/Summer19UL17_V5_MC_L3Absolute_AK4PFchs.txt","");
      ResJetPar = new JetCorrectorParameters("data/ultralegacy/jec/Summer19UL17_V5_MC_L2L3Residual_AK4PFchs.txt","");
    }
    else if(year=="UL2018"){
      L1JetPar  = new JetCorrectorParameters("data/ultralegacy/jec/Summer19UL18_V5_MC_L1FastJet_AK4PFchs.txt","");
      L2JetPar  = new JetCorrectorParameters("data/ultralegacy/jec/Summer19UL18_V5_MC_L2Relative_AK4PFchs.txt","");
      L3JetPar  = new JetCorrectorParameters("data/ultralegacy/jec/Summer19UL18_V5_MC_L3Absolute_AK4PFchs.txt","");
      ResJetPar = new JetCorrectorParameters("data/ultralegacy/jec/Summer19UL18_V5_MC_L2L3Residual_AK4PFchs.txt","");
    }
    else if(year=="2024"||year=="2025"){ // CG 260501 https://github.com/cms-jet/JECDatabase/blob/master/textFiles/Summer23BPixPrompt23_V1_MC/Summer23BPixPrompt23_V1_MC_L2L3Residual_AK4PFPuppi.txt  [2025: 2024 JEC placeholder -- FIXME]
      L1JetPar  = new JetCorrectorParameters("data/ultralegacy/jec/Summer23BPixPrompt23_V1_MC_L1FastJet_AK4PFPuppi.txt","");
      L2JetPar  = new JetCorrectorParameters("data/ultralegacy/jec/Summer24Prompt24_V1_MC_L2Relative_AK4PFPuppi.txt","");
      L3JetPar  = new JetCorrectorParameters("data/ultralegacy/jec/Summer23BPixPrompt23_V1_MC_L3Absolute_AK4PFPuppi.txt","");
      ResJetPar = new JetCorrectorParameters("data/ultralegacy/jec/Summer23BPixPrompt23_V1_MC_L2L3Residual_AK4PFPuppi.txt","");
    }

    //  Load the JetCorrectorParameter objects into a vector, IMPORTANT: THE ORDER MATTERS HERE !!!! 
    vector<JetCorrectorParameters> vPar; vPar.clear();
    vPar.push_back(*L1JetPar);
    vPar.push_back(*L2JetPar);
    vPar.push_back(*L3JetPar);
    vPar.push_back(*ResJetPar);
    static FactorizedJetCorrector *jetCorrector = 0; 
    JetCorrector = new FactorizedJetCorrector(vPar);

    delete L1JetPar;
    delete L2JetPar;
    delete L3JetPar;
    delete ResJetPar;
  }
  // JEC systs
  if(year=="2016") JecUnc  = new JetCorrectionUncertainty("data/prelegacy/jec/Summer16_07Aug2017_V11_MC_Uncertainty_AK4PFchs.txt");
  else if(year=="2017") JecUnc  = new JetCorrectionUncertainty("data/prelegacy/jec/Fall17_17Nov2017_V32_MC_Uncertainty_AK4PFchs.txt");
  else if(year=="2018") JecUnc  = new JetCorrectionUncertainty("data/prelegacy/jec/Autumn18_V19_MC_Uncertainty_AK4PFchs.txt");
  else if(year=="UL2016_preVFP") JecUnc  = new JetCorrectionUncertainty("data/ultralegacy/jec/Summer19UL16APV_V7_MC_Uncertainty_AK4PFchs.txt");
  else if(year=="UL2016") JecUnc  = new JetCorrectionUncertainty("data/ultralegacy/jec/Summer19UL16_V7_MC_Uncertainty_AK4PFchs.txt");
  else if(year=="UL2017") JecUnc  = new JetCorrectionUncertainty("data/ultralegacy/jec/Summer19UL17_V5_MC_Uncertainty_AK4PFchs.txt");
  else if(year=="UL2018") JecUnc  = new JetCorrectionUncertainty("data/ultralegacy/jec/Summer19UL18_V5_MC_Uncertainty_AK4PFchs.txt");
  else if(year=="2022") JecUnc  = new JetCorrectionUncertainty("data/ultralegacy/jec/Summer19UL18_V5_MC_Uncertainty_AK4PFchs.txt"); //FIXME Run 3
  else if(year=="2023") JecUnc  = new JetCorrectionUncertainty("data/ultralegacy/jec/Summer19UL18_V5_MC_Uncertainty_AK4PFchs.txt");
  else if(year=="2024"||year=="2025") JecUnc  = new JetCorrectionUncertainty("data/Run3/jec/Winter24Prompt24_V1_MC_Uncertainty_AK4PFPuppi.txt"); // CG 260501 (2025: 2024 placeholder -- FIXME)

//  JecUnc = new JetCorrectionUncertainty(Sample_Year::JECUncertFile);

  // get list of files in a directory to calculate w_lumi
  // w_lumi = xsec[fb] * genWeight / sum(genWeights)
  // => https://twiki.cern.ch/twiki/bin/view/Main/CMGMonojetAnalysisTools
  //vector<TString> files = globVector(Form("/xrootd/%s/*/*.root", inputdir.Data())); 
  vector<TString> files; files.clear();
  files = getFileListFromFile(Form("flist/%s/flist_%s.txt", year.Data(), process.Data()));
  vector<TString> files_original; files_original.clear();
  files_original = files; 
  for(int ifile=0; ifile<files.size(); ifile++)
  {
    // [OUT] processing flist is already printed once by getFileListFromFile above
    if(useCondor) files.at(ifile).ReplaceAll("/xrootd","root://cms-xrdr.private.lo:2094//xrd");
  }

  cout<<process<<endl;
  float sumWeights = 1;
  int nfiles = files.size();
  int filenumber = 0;
  cout << " Total number of files: " << files.size() << endl; 
  if(!isData)
  {
    // [OPT] sumWeights from the Runs tree (genEventSumw), summed over the WHOLE
    //       process (all chunks). A split or non-split flist of the same proc
    //       therefore yields the same normalization. No Events-tree loop needed.

    // 1) base proc name = process with a trailing _<chunkIndex> stripped
    TString base_proc = process;
    {
      Ssiz_t us = base_proc.Last('_');
      if(us>0){
        TString suf = base_proc(us+1, base_proc.Length()-us-1);
        if(suf.Length()>0 && suf.IsDigit()) base_proc.Remove(us);
      }
    }

    // 2) gather every flist of this proc: flist_<base>.txt and flist_<base>_<k>.txt
    vector<TString> proc_flists = globVector(Form("flist/%s/flist_%s*.txt", year.Data(), base_proc.Data()));
    TString expect = Form("flist_%s", base_proc.Data());

    // 3) union of all root files (dedup) so overlapping master+chunks count once.
    //    Read silently here (getFileListFromFile would cout every path -> noisy).
    std::unordered_set<std::string> uniq;
    int n_used_flists = 0;
    for(int k=0; k<(int)proc_flists.size(); k++){
      TString bn = proc_flists.at(k);
      Ssiz_t sl = bn.Last('/'); if(sl>=0) bn = bn(sl+1, bn.Length()-sl-1);
      if(!bn.BeginsWith(expect)) continue;
      TString mid = bn(expect.Length(), bn.Length()-expect.Length()); // ".txt" or "_<k>.txt"
      bool ok = (mid==".txt");
      if(!ok && mid.BeginsWith("_") && mid.EndsWith(".txt")){
        TString num = mid(1, mid.Length()-1-4);
        ok = (num.Length()>0 && num.IsDigit());
      }
      if(!ok) continue;
      n_used_flists++;
      std::ifstream fin(proc_flists.at(k).Data());
      std::string fl;
      while(std::getline(fin, fl)){
        if(fl.empty() || fl.find("#")!=std::string::npos) continue;
        uniq.insert(fl);
      }
      fin.close();
    }
    cout << " [sumW] reading " << n_used_flists << " chunk flist(s) for global sumWeights ..." << endl;

    // 4) sum genEventSumw over the Runs tree of all unique files
    TChain *runch = new TChain("Runs");
    if(uniq.empty()){
      cout << " [WARNING] no proc flist matched base '" << base_proc
           << "'. Falling back to the processed chunk only -> sumWeights will be WRONG!" << endl;
      for(int j=0; j<(int)files.size(); j++) runch->Add(files.at(j));
    } else {
      for(const auto& p : uniq) runch->Add(p.c_str());
    }
    TH1D *h = new TH1D("h","h",1,-1,1);
    runch->Draw("0>>h", "genEventSumw", "goff");
    sumWeights = h->Integral();
    cout << " base proc        : " << base_proc << endl;
    cout << " #files for sumw  : " << (uniq.empty()? (int)files.size() : (int)uniq.size()) << endl;
    cout << " sumWeights(Runs) : " << std::fixed << std::setprecision(1) << sumWeights << endl;
    cout << "-----------------------------------------------------------------------" << endl;
    delete h;
    delete runch;
  }
  // 
//  vector<TString> files_processed = getFileListFromFile(Form("flist/%s", list_processed.Data())); 
  vector<TString> files_processed; files_processed.clear();
  // [OUT] read the processed-file list silently (getFileListFromFile would cout the whole list again)
  {
    std::ifstream fin(Form("flist/%s/%s", year.Data(), list_processed.Data()));
    std::string fl;
    while(std::getline(fin, fl)){
      if(fl.empty() || fl.find("#")!=std::string::npos) continue;
      files_processed.push_back(TString(fl));
    }
    fin.close();
  }

  // [OPT] build set for O(1) lookup instead of O(N*M) double loop
  std::unordered_set<std::string> processed_set;
  for(int j=0; j<(int)files_processed.size(); j++) processed_set.insert(files_processed.at(j).Data());

  auto start_time = std::chrono::high_resolution_clock::now();

  for(int i=0; i<files.size(); i++)
  {
    // check if a file is already there in the output directory
    // if it does, skip it  ([OPT] O(1) set lookup)
    TObjArray *tokens = files.at(i).Tokenize("/");
    TString outputfile = (dynamic_cast<TObjString*>(tokens->At(tokens->GetEntries()-1)))->GetString();
    outputfile.ReplaceAll(".root", Form("_fatjetbaby_%s.root", process.Data()));
    bool file_is_processed = (processed_set.count(outputfile.Data()) > 0);

    if(file_is_processed == true)
    { 
      cout << "file already exists in " << outputdir << endl; 
      cout << "skip it!" << endl;
      continue;
    }
    //cout << "processing " << files.at(i) << endl;   // [OUT] redundant with " processing file :" inside the function
    process_nano_Run3(files.at(i), outputdir, sumWeights, process, nfiles, filenumber, year);

    auto current_time = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed = current_time - start_time;

    // [TIMING] 시간 측정 코드: 처리 시작 이후 경과한 wall-clock 시간(초)
    cout << i << "th file is processed. (Elapsed time: " << elapsed.count() << " seconds)" << endl;
  }

  auto end_time = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> total_elapsed = end_time - start_time;
  cout << "=======================================================================" << endl;
  cout << " All files processed. Total elapsed time: "
       << std::fixed << std::setprecision(2) << total_elapsed.count()/60.0 << " min" << endl;
  cout << "=======================================================================" << endl;

  //delete JetCorrector;
  //delete JecUnc;

  return 0;
}
# endif
