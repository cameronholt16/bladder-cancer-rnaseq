# Sample matching

I used these scripts to match 15 RNA-seq runs to the numbered
samples in the authors' published gene count matrix.

I found a likely assignment for all 15 samples, although some
matches are considerably less convincing than others.

For the motivation, results and remaining uncertainty, see
[my write-up](../docs/sample_matching.md).

## Scripts

- `match_runs.py` compares gene expression profiles and identifies
  candidate matches.
- `plot_matches.py` generates a heatmap of the correlation matrix.

## Inputs

- The 15 STAR `ReadsPerGene.out.tab` files generated during alignment,
  included in `data/star_counts/` to allow sample matching to be
  reproduced without repeating the alignment.
- The authors' raw gene count matrix, available from
  [GEO (GSE195768)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE195768).

I've linked to the original count matrix, rather than providing it, as I don't know anything about republishing people's data. The downside of this is that you need to make sure the file paths match my conventions (described below) to reproduce the analysis.

## Running locally

Requires Python 3 and NumPy.

From the repository root, create a directory for the published counts:

```bash
mkdir -p data/raw
```

On the GEO page linked above, scroll down to the supplementary files
and download `GSE195768_tablecounts_raw.csv.gz` into `data/raw/`.
Leave the file compressed.

Run:

```bash
python3 sample_matching/match_runs.py data/raw/GSE195768_tablecounts_raw.csv.gz \
    data/star_counts --out results/sample_matching
```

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
