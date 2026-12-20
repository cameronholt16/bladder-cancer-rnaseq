#!/bin/bash
#SBATCH --job-name=download_reads
#SBATCH --partition=scc-cpu
#SBATCH --constraint=inet
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=08:00:00
#SBATCH --output=logs/download_%j.out
#SBATCH --error=logs/download_%j.err

set -euo pipefail

# Ensure we're inside a SLURM allocation
: "${SLURM_JOB_ID:?Not running under SLURM}"

cd "$SLURM_SUBMIT_DIR"

export PATH="$PWD/envs/bioinfo/bin:$PATH"

hostname
fastq-dump --version

# Test NCBI connectivity with 100 spots
make -f scripts/cams_first_toolbox/reads.mk get_fastq_reads \
    SRR=SRR17832715 \
    N_READS=100 \
    READABLE_SAMPLE_NAME=SRR17832715_test

test -s data/reads/SRR17832715_test.reads/SRR17832715_test_1.fastq
test -s data/reads/SRR17832715_test.reads/SRR17832715_test_2.fastq

echo "Download test successful"

# Download the remaining samples
while read -r srr; do

    [[ "$srr" == "SRR17832729" ]] && continue

    echo "Downloading $srr"

    make -f scripts/cams_first_toolbox/reads.mk get_fastq_reads \
        SRR="$srr" \
        N_READS=1000000 \
        READABLE_SAMPLE_NAME="${srr}_1M"

    test -s "data/reads/${srr}_1M.reads/${srr}_1M_1.fastq"
    test -s "data/reads/${srr}_1M.reads/${srr}_1M_2.fastq"

done < data/metadata/srr_ids.txt

echo "All downloads complete"
