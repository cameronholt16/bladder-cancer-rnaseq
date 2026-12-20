#!/bin/bash
#SBATCH --job-name=star_index
#SBATCH --partition=scc-cpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=jobs/star_index_%j.out
#SBATCH --error=jobs/star_index_%j.err

set -e

cd "$PROJECT_DIR/bladder_cancer"

export PATH="$PWD/envs/bioinfo/bin:$PATH"

make -f scripts/cams_first_toolbox/reference_genome.mk \
    star_index \
    START_SMALL=false \
    NUMBER_OF_THREADS="$SLURM_CPUS_PER_TASK"
