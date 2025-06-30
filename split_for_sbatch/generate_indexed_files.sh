#!/bin/bash

tag="Run2022C"
n=18

base_file="../process_nano.cpp"
outdir="../split_process_nano/${tag}"
mkdir -p "$outdir"

for i in $(seq 1 $n); do
    new_file="${outdir}/process_nano_${i}.cpp"
    new_name="process_nano_${i}"

    sed -e "s/process_nano/${new_name}/g" \
        -e "s|flist/%s/flist_%s.txt|flist/2022/split_flist_${tag}/flist_%s_${i}.txt|g" \
        "$base_file" > "$new_file"

    echo "Created $new_file"
done

