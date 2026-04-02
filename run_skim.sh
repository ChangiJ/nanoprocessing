#!/bin/bash

for mass in 1500 1600 1700 1800 1900 2000 2100 2200 2300 2400 2500
do
./skim.exe 2023 SMS-T1tbs_RPV_mGluino${mass}_TuneCP5_13p6TeV-madgraphMLM-pythia8 trig
done
