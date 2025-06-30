import os

tag = "Run2022C"
input_filename = f"../flist/2022/flist_{tag}.txt"
n_split = 18  

out_dir = f"../flist/2022/split_flist_{tag}"
os.makedirs(out_dir, exist_ok=True)

with open(input_filename, 'r') as infile:
    lines = infile.readlines()

chunk_size = (len(lines) + n_split - 1) // n_split

for i in range(n_split):
    chunk_lines = lines[i*chunk_size : (i+1)*chunk_size]
    output_file = os.path.join(out_dir, f"flist_{tag}_{i+1}.txt")
    with open(output_file, 'w') as f:
        f.writelines(chunk_lines)

print(f"Successfully split into {n_split} files in {out_dir}")

