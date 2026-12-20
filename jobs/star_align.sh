#!/bin/bash
#SBATCH --job-name=star_align
#SBATCH --partition=scc-cpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --output=jobs/star_align_%j.out
#SBATCH --error=jobs/star_align_%j.err

set -e

cd "$PROJECT_DIR/bladder_cancer"
export PATH="$PWD/envs/bioinfo/bin:$PATH"

for SRR in $(cat data/metadata/srr_ids.txt); do

    echo "Processing $SRR"

    SAMPLE="${SRR}_1M"

    test -s "data/reads/$SAMPLE.reads/${SAMPLE}_1.fastq"
    test -s "data/reads/$SAMPLE.reads/${SAMPLE}_2.fastq"

    make -f scripts/cams_first_toolbox/align_reads.mk \
        star_align \
        SRR="$SRR" \
        READABLE_SAMPLE_NAME="$SAMPLE" \
        START_SMALL=false \
        NUMBER_OF_THREADS="$SLURM_CPUS_PER_TASK" \
        RESULTS_DIR=results/full_genome \
        STAR_EXTRA_ARGS="--quantMode GeneCounts"

done
