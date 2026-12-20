# Matching 15 bladder tumour RNA-seq runs to the GSE195768 count matrix

The [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE195768) provides a raw gene count matrix with columns labelled `Sample 1` through `Sample 15`. Which public sequencing run best matches each column? This analysis compares expression profiles without assuming that accession order and column order agree.

**Status** · The depth simulation and software checks are complete. The run-to-column assignments still need the 15 measured STAR count files. The simulation does not establish any real match.

## Inputs

- The original compressed `GSE195768_tablecounts_raw.csv.gz` from GEO. Its contents are tab-separated, with 57,820 Ensembl gene IDs.
- The 15 STAR `ReadsPerGene.out.tab` files from SRR17832715 through SRR17832729. The script expects names like `SRR17832715_1M.star.ReadsPerGene.out.tab` in a folder or its subdirectories. Hidden staging folders are ignored.

Each profile uses the first million paired reads from one run, aligned against GRCh37.p13 with GENCODE v19 and STAR GeneCounts. The initial workflow uses the FASTQs as downloaded. This is a sample-matching analysis. It does not claim to reproduce the study's trimming, full-depth quantification, or downstream differential expression results.

## Run locally

From the repository root, with this folder saved as `sample_matching/`, install NumPy in a Python 3 environment if needed. The example uses `data/raw/` for the published file and `data/star_counts/` for the 15 small count files. Substitute your own paths if they differ.

```bash
python3 -m pip install numpy
python3 sample_matching/match_runs.py data/raw/GSE195768_tablecounts_raw.csv.gz \
    data/star_counts --out results/sample_matching
```

Only the gene count files are required from the cluster. There is no need to transfer FASTQs, SAM files or the index. Keep sequencing data and personal cluster details out of the public repository.

## Method

1. Join by Ensembl gene ID after removing version suffixes. Stop if duplicate or unmatched IDs make the comparison ambiguous. Exclude STAR's four summary rows.
2. Use STAR column 3 for the primary comparison. In the first pilot, SRR17832715, it assigned 241,394 pairs versus 16,804 in column 4. Check the direction in each run using the totals in the output.
3. Calculate counts per million assigned counts in each profile, then apply log2(CPM + 1). Keep genes reaching at least 1 CPM in at least three published columns. This filter retains 21,495 genes and is fixed before scoring the runs.
4. Calculate all 225 Pearson correlations between the 15 reconstructed profiles and 15 published profiles. Also repeat the ranking with unstranded counts and with two disjoint random halves of the selected genes (seed 42).

## Interpreting the results

`correlations.tsv` contains all 225 scores. `candidates.tsv` lists the best candidate per run, its correlation, the runner-up and the following checks.

| Field | Meaning |
| --- | --- |
| r_gap | Best correlation minus the next-highest correlation for the same run |
| column_gap | Correlation minus the strongest competing run for that published column |
| reciprocal | The candidate is the unique best match in both directions |
| unstranded_best | Best match using STAR column 2 |
| half_A_best, half_B_best | Best matches from two disjoint gene sets |

Check for repeated winners, small margins in either direction, disagreement between gene sets or a change of winner with unstranded counts. The margins are descriptive, not probabilities. Leave ambiguous rows unresolved. No algorithm forces a complete pairing. Document a separate metadata crosswalk before translating SRR accessions to tumour names or subtypes.

## How much information survives subsampling?

```bash
python3 sample_matching/match_runs.py data/raw/GSE195768_tablecounts_raw.csv.gz --simulate
```

With NumPy 2.3.5 and seed 42, each of 100 rounds drew 241,394 counts per published column from its own empirical gene proportions using a multinomial model. All 1,500 simulated profiles ranked their source column first, including the reciprocal check. The median gap over the runner-up was 0.0916 and the smallest was 0.0647.

This is an optimistic depth-only check because the profiles were sampled from the same reference used for matching. It does not model mapping, differences in preprocessing, per-run variability in assignment rate, or the choice of the first million read pairs. The simulated gaps are not acceptance thresholds for real data.
