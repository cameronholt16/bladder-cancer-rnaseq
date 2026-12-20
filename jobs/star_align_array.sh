#!/bin/bash
#SBATCH --job-name=star_align
#SBATCH --partition=scc-cpu
#SBATCH --account=scc_umin_pape
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=jobs/star_align_%A_%a.out
#SBATCH --error=jobs/star_align_%A_%a.err

# Run these from the bladder_cancer project root, in order.
#   bash jobs/star_align_array.sh --check
#   sbatch --array=1 jobs/star_align_array.sh
#   sbatch --array=2-15%2 jobs/star_align_array.sh    # after reviewing the pilot
# Keep the manifest and toolbox unchanged while jobs are queued or running.
set -euo pipefail

fail() { echo "ERROR: $*" >&2; exit 1; }
nonempty() { [[ -f "$1" && -s "$1" ]] || fail "Missing or empty file: $1"; }

cd "${PROJECT_DIR:?Expected the GWDG project directory}/bladder_cancer"
export PATH="$PWD/envs/bioinfo/bin:$PATH"

toolbox=scripts/cams_first_toolbox/align_reads.mk
manifest=data/metadata/srr_ids.txt
index=data/reference_genome/GRCh37_GENCODE19/indices/star
root=results/full_genome

# Use the order of the SRRs in the manifest, ignoring whitespace and empty lines.
# These 15 accessions are the 1M pilot cohort. The separate _test reads are unused.
nonempty "$manifest"
runs=$(awk '{ sub(/\r$/, ""); for (i=1; i<=NF; i++) print $i }' "$manifest")
mapfile -t ids <<< "$runs"
[[ ${#ids[@]} -eq 15 ]] || fail "Expected 15 accessions in $manifest. Found ${#ids[@]}."
declare -A seen=()
for id in "${ids[@]}"; do
    [[ $id =~ ^SRR178327(1[5-9]|2[0-9])$ ]] || fail "Unexpected accession: $id"
    [[ -z ${seen[$id]+x} ]] || fail "Duplicate accession: $id"
    seen[$id]=1
done

check_pair() {
    local name="$1"
    nonempty "data/reads/$name.reads/${name}_1.fastq"
    nonempty "data/reads/$name.reads/${name}_2.fastq"
}

nonempty "$toolbox"
for part in Genome SA SAindex genomeParameters.txt geneInfo.tab sjdbList.fromGTF.out.tab; do
    nonempty "$index/$part"
done

# Read the expected gene count before running any alignments.
genes=$(awk 'NR==1 {print $1; exit}' "$index/geneInfo.tab")
[[ $genes =~ ^[1-9][0-9]*$ ]] || fail "Cannot read gene count from the STAR index."

# --check is safe to run on the login node. It reads paths and prints a Make dry run.
if [[ ${1:-} == --check ]]; then
    for i in "${!ids[@]}"; do
        check_pair "${ids[i]}_1M"
        printf '%2d  %s_1M\n' "$((i+1))" "${ids[i]}"
    done
    task=1
    threads=8
else
    [[ $# -eq 0 ]] || fail "Use --check or submit with sbatch --array=..."
    task=${SLURM_ARRAY_TASK_ID:?Submit with sbatch --array=1 for the pilot}
    threads=${SLURM_CPUS_PER_TASK:?Missing CPU allocation}
fi
[[ $task =~ ^([1-9]|1[0-5])$ ]] || fail "Choose an array task from 1 to 15."
srr=${ids[task-1]}
sample=${srr}_1M
final="$root/$sample"
check_pair "$sample"

align() {
    local out="$1"
    shift
    make "$@" -f "$toolbox" star_align \
        SRR="$srr" READABLE_SAMPLE_NAME="$sample" START_SMALL=false \
        STAR_INDEX_DIR="$index" NUMBER_OF_THREADS="$threads" \
        RESULTS_DIR="$out" STAR_EXTRA_ARGS="--quantMode GeneCounts"
}

if [[ ${1:-} == --check ]]; then
    echo "Pilot dry run for $sample ($genes genes in the index)"
    preview=$(align "$root/.preview" -n)
    printf '%s\n' "$preview"
    [[ $preview == *"--quantMode GeneCounts"* ]] || fail "Check STAR_EXTRA_ARGS in $toolbox."
    exit 0
fi

# Give each task a private directory on the same filesystem as its final result.
mkdir -p "$root"
[[ ! -e "$final" && ! -L "$final" ]] || fail "Already exists, leaving untouched: $final"
tmp=$(mktemp -d "$root/.$sample.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
prefix="$tmp/$sample.star."
echo "Task $task, sample $sample, $threads CPUs, index $index"
if ! align "$tmp"; then
    if [[ -s ${prefix}Log.out ]]; then tail -n 25 "${prefix}Log.out" >&2; fi
    fail "STAR alignment failed for $sample"
fi

# Check how much STAR processed. The sample names here refer to 1M read pairs.
log="${prefix}Log.final.out"
counts="${prefix}ReadsPerGene.out.tab"
nonempty "$tmp/$sample.aligned_reads.sam"
nonempty "$log"
nonempty "$counts"
cat "$log"
pairs=$(awk -F'|' '/Number of input reads/ {print $2+0; exit}' "$log")
[[ $pairs == 1000000 ]] || fail "Expected 1000000 pairs, STAR reported ${pairs:-no count}."

# Compare the number of gene rows with the index. Keep all three count columns.
awk -v expected="$genes" '
    NF != 4 || $2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/ || $4 !~ /^[0-9]+$/ {bad=1}
    NR <= 4 && $1 !~ /^N_/ {bad=1}
    NR > 4 {u+=$2; a+=$3; b+=$4}
    END {
        if (bad || NR != expected+4) exit 1
        printf "Genes: %d. Assigned pairs in columns 2, 3, 4: %d, %d, %d\n", NR-4, u, a, b
    }
' "$counts" || fail "Unexpected gene counts table for $sample. Expected $genes gene rows."

# Publish the whole sample at once. Do not overwrite another job's results.
mv -nT -- "$tmp" "$final"
[[ ! -d "$tmp" ]] || fail "Another task created $final first."
trap - EXIT
echo "Completed $sample in $final"

