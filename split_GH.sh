#!/bin/bash

YEAR=2024
CHUNK_SIZE=50
DATASETS=("G" "H")
BASE_DIR="/home/jchg3876/nanoprocessing"
FLIST_DIR="${BASE_DIR}/flist/${YEAR}"
SUBMIT_DIR="${BASE_DIR}/condor/submit_scripts/${YEAR}"

# 안전장치: 백업 폴더 생성
mkdir -p ${FLIST_DIR}/backup
mkdir -p ${SUBMIT_DIR}/backup

cd ${FLIST_DIR}

for DS in "${DATASETS[@]}"; do
    RUN_NAME="Run${YEAR}${DS}"
    FLIST="flist_${RUN_NAME}.txt"
    ORIGINAL_SLURM="${SUBMIT_DIR}/slurm_${RUN_NAME}.sh"

    if [ ! -f "${FLIST}" ]; then
        echo "⚠️  ${FLIST} 파일을 찾을 수 없어 건너뜁니다."
        continue
    fi

    echo "🔄 ${RUN_NAME} 분할 작업을 시작합니다..."

    # 1. 원본 파일 백업 및 이동 (중복 실행 방지)
    cp ${FLIST} ${FLIST_DIR}/backup/
    mv ${FLIST} ${FLIST_DIR}/backup/original_${FLIST}
    if [ -f "${ORIGINAL_SLURM}" ]; then
        mv ${ORIGINAL_SLURM} ${SUBMIT_DIR}/backup/
    fi

    # 2. 100줄씩 쪼개기 (temp_split_Run2024G_000, 001... 형태)
    split -l ${CHUNK_SIZE} -d -a 3 ${FLIST_DIR}/backup/${FLIST} temp_split_${RUN_NAME}_

    # 3. 쪼개진 파일 이름 변경 및 Slurm 스크립트 생성
    INDEX=1
    for FILE in temp_split_${RUN_NAME}_*; do
        # 분할된 flist 이름 지정
        NEW_FLIST="flist_${RUN_NAME}_${INDEX}.txt"
        mv ${FILE} ${NEW_FLIST}

        # 분할된 Slurm 스크립트 경로 지정
        SLURM_SCRIPT="${SUBMIT_DIR}/slurm_${RUN_NAME}_${INDEX}.sh"

        # Slurm 스크립트 내용 작성
        cat <<EOF > ${SLURM_SCRIPT}
#!/bin/sh
#SBATCH -J ${YEAR}_${RUN_NAME}_${INDEX}
#SBATCH --time=7-00:00:00
#SBATCH -o ${SUBMIT_DIR}/out/out_%x.o%j.txt
#SBATCH -e ${SUBMIT_DIR}/err/err_%x.e%j.txt

cd ${BASE_DIR}
./process_nano2024.exe /data3/store/data/${YEAR}/${RUN_NAME}/ /data3/trigeff_test/processed_260331_trigeff_data/${YEAR}/${RUN_NAME} ${RUN_NAME}_${INDEX} ${NEW_FLIST} ${YEAR}
EOF

        # 스크립트에 실행 권한 부여
        chmod +x ${SLURM_SCRIPT}
        ((INDEX++))
    done

    echo "✅ ${RUN_NAME} 분할 완료: 총 $((INDEX-1))개의 청크가 세팅되었습니다."
    echo "--------------------------------------------------------"
done
