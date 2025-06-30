import os

tag = "Run2022C"
n_split = 18

base_dir = f"../condor/submit_scripts/2022/split_slum/{tag}"
os.makedirs(base_dir, exist_ok=True)

out_dir = os.path.join(base_dir, "out")
err_dir = os.path.join(base_dir, "err")
os.makedirs(out_dir, exist_ok=True)
os.makedirs(err_dir, exist_ok=True)

template = """#!/bin/sh
#SBATCH -J 2022_{tag}_{num}
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -o {out_path}/out_%x.o%j.txt
#SBATCH -e {err_path}/err_%x.e%j.txt
cd /home/jchg3876/nanoprocessing
srun ./split_exe/{tag}/process_nano_{num}.exe /data3/store/data/Run3/SingleMuonDataSet/2022/{tag}/ /data3/trigeff_test/processed_250402_trigeff_data/2022/{tag} {tag} flist/2022/split_flist_{tag}/flist_{tag}_{num}.txt 2022
"""

for i in range(1, n_split + 1):
    filename = os.path.join(base_dir, f"slurm_{tag}_{i}.sh")
    content = template.format(
        tag=tag,
        num=i,
        out_path=out_dir,
        err_path=err_dir
    )
    with open(filename, "w") as f:
        f.write(content)

print(f"Created SLURM scripts in: {base_dir}")

