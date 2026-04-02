#!/bin/sh

# set env to use an appropriate version of ROOT that comes with CMSSW_7_1_0
#source /cvmfs/cms.cern.ch/cmsset_default.sh
#cd /cvmfs/cms.cern.ch/slc7_amd64_gcc700/cms/cmssw/CMSSW_10_5_0/src
#cmsenv
#cd -

# compile scripts
#  - note that fastsim path is correctly set
#g++ process_nano.cpp  `fastjet-config --cxxflags --libs --plugins` `root-config --cflags --glibs` -o process_nano.exe
g++  process_nano.cpp JetCorrectorParameters.cpp FactorizedJetCorrector.cpp SimpleJetCorrector.cpp JetCorrectionUncertainty.cpp SimpleJetCorrectionUncertainty.cpp BTagCalibrationStandalone.cpp `fastjet-config --cxxflags --libs --plugins` `root-config --cflags --glibs` -o process_nano.exe
g++  process_nano_Run3.cpp JetCorrectorParameters.cpp FactorizedJetCorrector.cpp SimpleJetCorrector.cpp JetCorrectionUncertainty.cpp SimpleJetCorrectionUncertainty.cpp BTagCalibrationStandalone.cpp `fastjet-config --cxxflags --libs --plugins` `root-config --cflags --glibs` -o process_nano_Run3.exe
g++  process_nano2024.cpp JetCorrectorParameters.cpp FactorizedJetCorrector.cpp SimpleJetCorrector.cpp JetCorrectionUncertainty.cpp SimpleJetCorrectionUncertainty.cpp BTagCalibrationStandalone.cpp `fastjet-config --cxxflags --libs --plugins` `root-config --cflags --glibs` -o process_nano2024.exe
################################ CG
#for i in $(seq 1 18); do
#    cpp_file="./split_process_nano/process_nano_${i}.cpp"
#    exe_file="process_nano_${i}.exe"
#    echo "Compiling $cpp_file -> $exe_file"
#    g++ "$cpp_file" JetCorrectorParameters.cpp FactorizedJetCorrector.cpp SimpleJetCorrector.cpp JetCorrectionUncertainty.cpp SimpleJetCorrectionUncertainty.cpp BTagCalibrationStandalone.cpp -I. `fastjet-config --cxxflags --libs --plugins` `root-config --cflags --glibs` -o "$exe_file"
#done

################################### CG
g++ skim.cpp  `root-config --cflags --glibs` -o skim.exe
g++ norm_weights.cpp  `root-config --cflags --glibs` -o norm_weights.exe
g++ norm_weights_pdf.cpp  `root-config --cflags --glibs` -o norm_weights_pdf.exe
g++ norm_weights_pdf_gemini.cpp  `root-config --cflags --glibs` -o norm_weights_pdf_gemini.exe

# copy executables to home directory so that they can be picked up by condor
#cp process_nano.exe $HOME
#cp skim.exe         $HOME
cp norm_weights.exe $HOME
#cp condor/run.sh $HOME

mkdir -p condor/submit_scripts/2016/log/
mkdir -p condor/submit_scripts/2017/log/
mkdir -p condor/submit_scripts/2018/log/

mkdir -p condor/submit_scripts_norm/2016/log/
mkdir -p condor/submit_scripts_norm/2017/log/
mkdir -p condor/submit_scripts_norm/2018/log/

#cp condor/run.sh condor/submit_scripts/2016
#cp condor/run.sh condor/submit_scripts/2017
#cp condor/run.sh condor/submit_scripts/2018
#cp process_nano.exe condor/submit_scripts/2016
#cp process_nano.exe condor/submit_scripts/2017
#cp process_nano.exe condor/submit_scripts/2018

#cp condor/run_norm.sh condor/submit_scripts_norm/2016
#cp condor/run_norm.sh condor/submit_scripts_norm/2017
#cp condor/run_norm.sh condor/submit_scripts_norm/2018

#cp norm_weights.exe condor/submit_scripts_norm/2016
#cp norm_weights.exe condor/submit_scripts_norm/2017
#cp norm_weights.exe condor/submit_scripts_norm/2018

# make folders for flists
mkdir -p ~/flist/2016
mkdir -p ~/flist/2017
mkdir -p ~/flist/2018
mkdir -p Running
