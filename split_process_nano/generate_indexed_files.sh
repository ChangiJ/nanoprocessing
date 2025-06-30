#!/bin/bash

# 원본 파일
base_file="process_nano.cpp"

# 인덱스 범위
for i in $(seq 1 18); do
    new_file="process_nano_${i}.cpp"
    new_name="process_nano_${i}"

    # 복사 + process_nano 이름 변경 + flist 경로 변경까지 포함
    sed -e "s/process_nano/${new_name}/g" \
        -e "s|flist_%s.txt|flist_%s_${i}.txt|g" \
        "$base_file" > "$new_file"

    echo "Created $new_file with internal name $new_name and updated flist line"
done

