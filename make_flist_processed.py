#!/usr/bin/env python
import sys
import os
import os.path
import getpass
import re
import glob

#############################################################################
# After processed, we need to get the path of the processed file for skimming
#############################################################################

username = getpass.getuser()
year = sys.argv[1]
datamc = sys.argv[2]

if datamc == "data":
  if year == "UL2016_preVFP": inputdir="/data3/nanoprocessing/processed_241201_data/UL2016_preVFP"
  elif year == "UL2016": inputdir="/data3/nanoprocessing/processed_241201_data/UL2016"             #2016F
  elif year == "UL2017": inputdir="/data3/nanoprocessing/processed_241201_data/UL2017"
  #elif year == "UL2018": inputdir="/data3/nanoprocessing/processed_241201_data/UL2018"
  elif year == "UL2018": inputdir="/data3/nanoprocessing/processed_241201_data_hem/UL2018"
  elif year == "2022": inputdir="/data3/trigeff_test/processed_250402_trigeff_data/2022" #CG
  elif year == "2023": inputdir="/data3/trigeff_test/processed_250402_trigeff_data/2023" #CG
  elif year == "2024": inputdir="/data3/trigeff_test/processed_260325_trigeff_data/2024" #CG
  else:
    print("Wrong year --- [Ultra Legacy: UL2016_preVFP, UL2016, UL2017, UL2018")
elif datamc == "mc":
  if year == "UL2016_preVFP": inputdir="/data3/trigeff_test/processed_260204_trigeff_mc/UL2016_preVFP"
  elif year == "UL2016": inputdir="/data3/trigeff_test/processed_260204_trigeff_mc/UL2016"             #2016F
  elif year == "UL2017": inputdir="/data3/trigeff_test/processed_260204_trigeff_mc/UL2017"
  elif year == "UL2018": inputdir="/data3/trigeff_test/processed_260204_trigeff_mc/UL2018"
  elif year == "2023": inputdir="/data3/trigeff_test/processed_250922_trigeff_mc/2023"
  elif year == "2024": inputdir="/data3/trigeff_test/processed_260108_trigeff_mc/2024"
  else:
    print("Wrong year --- [Ultra Legacy: UL2016_preVFP, UL2016, UL2017, UL2018")
else:
    print("Wrong datamc --- You should type [data or mc] in lower case")

#########################################################

process_incl = glob.glob(inputdir+"/*/")

if datamc == "data":
  if year == "UL2016_preVFP": file_incl = glob.glob(inputdir+"/Run2016*/*")
  elif year == "UL2016": file_incl = glob.glob(inputdir+"/Run2016*/*")
  elif year == "UL2017": file_incl = glob.glob(inputdir+"/Run2017*/*")
  elif year == "UL2018": file_incl = glob.glob(inputdir+"/Run2018*/*")
  elif year == "2022": file_incl = glob.glob(inputdir+"/Run2022*/*") #CG
  elif year == "2023": file_incl = glob.glob(inputdir+"/Run2023*/*") #CG
  elif year == "2024": file_incl = glob.glob(inputdir+"/Run2024*/*") #CG
  else: file_incl = glob.glob(inputdir+"/*/*/*/*/*/*")
elif datamc == "mc":
  #file_incl = glob.glob(inputdir+"/*/*/*/*/*")
  file_incl = glob.glob(inputdir+"/*/*")

for process in process_incl:
  #proc = process.split("/")[-2].split("_13TeV")[0]
  proc = process.split("/")[-2]
  print(proc)

  flist = open("/home/"+username+"/nanoprocessing/flist/processed/"+year+"/flist_"+proc+".txt","w")

############ make flist ############
  for file in file_incl:
    if process in file: 
      flist.write(file+"\n")

  flist.close()



