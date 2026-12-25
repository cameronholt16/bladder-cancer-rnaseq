# Matching RNA-seq runs to published tumour samples

## Problem to solve

There’s a minor metadata problem in a [bladder cancer paper](https://www.nature.com/articles/s41388-023-02662-1) affecting its reproducibility: the tumour samples in `tablecounts_raw` (a supplementary file on
[GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE195768)) are labelled 1–15, but the samples on the NCBI page for the RNA-seq experiment have labels like `T2542`.

NCBI, of course, also has accession IDs like `GSM5849884`, and these run in ascending order, so you may think they correspond to samples 1–15 in ascending order.

<!-- Accession IDs: appropriate name? -->

However, the tumour names for [GSM5849890](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5849890) and [GSM5849891](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5849891) are mixed up (notice the titles don’t match the “tumor name in article” fields), so I don’t see any reason to be confident that the ordering of these samples has been preserved. I don’t see a clarification anywhere, so I attempt to resolve this ambiguity myself.

## Big picture method

`tablecounts_raw` shows the authors’ read counts for each gene for each sample. NCBI’s RNA-seq data have the raw read data and tumour names, so connecting the two should recover which sample is from which tumour.

Read counts per gene are obviously obtained by alignment, so all I have to do is align the reads to the genome and see how these compare to the published table.

## Detailed procedure

I believe the paper aligns using STAR 2.5.3a, so I used this version too. I believe they align against GRCh37 (hg19) with GENCODE v19 gene annotation, so I do the same.

STAR indexing and aligning are quite expensive, the human genome is large, and my laptop is bad, so I used Göttingen University’s HPC resources for most of this workflow.

<!-- Scripts used to reproduce the alignment and ultimately the counts per gene table: where? Put things on GitHub! -->

I note that the authors did some quality control on their reads that I skipped for now in the interest of time. I intend to come back to this, but thought it was unlikely that this would significantly affect the final result.

I downloaded a million reads from all 15 tumours and aligned them. I then used a [Python script](../sample_matching/match_runs.py) to generate a correlation matrix, hoping this would make the tumour name–sample number assignment clear.

The script does some basic data handling, making sure the IDs are in the right form, filtering out genes with almost no expression, taking log counts per million before calculating correlations, and (based on a glance at the STAR alignment) focusing on the reads per gene assuming forward-stranded sequencing.

The script does some simple tests for robustness and checks if the sample size was theoretically large enough with a simulation.

## Results

A heatmap of my resulting correlation matrix suggests the following identities.

![Correlation matrix heatmap](../results/sample_matching/sample-matches.png)

| Sample | Tumour | Run | Pearson r |
| ------ | ------ | --- | --------- |
| 1 | T2542 | SRR17832729 | 0.888 |
| 2 | T839 | SRR17832728 | 0.906 |
| 3 | T877 | SRR17832727 | 0.915 |
| 4 | T1175 | SRR17832726 | **0.703** |
| 5 | T1211_2 | SRR17832724 | **0.628** |
| 6 | T1156 | SRR17832723 | 0.923 |
| 7 | T1025 | SRR17832722 | 0.925 |
| 8 | T813_1 | SRR17832725 | 0.917 |
| 9 | T791_2 | SRR17832721 | 0.923 |
| 10 | T1033 | SRR17832720 | 0.916 |
| 11 | T924_1 | SRR17832719 | 0.924 |
| 12 | T1087_1 | SRR17832718 | 0.927 |
| 13 | T391 | SRR17832717 | 0.929 |
| 14 | T3395 | SRR17832716 | 0.905 |
| 15 | T447 | SRR17832715 | 0.909 |

`SRR17832724` matched Sample 5 best (r = 0.628), but 10 other runs correlated more strongly with that column. Sample 4 was a reciprocal match by a narrow margin (0.007). These two runs had the fewest gene-assigned pairs (28,552 and 50,516, respectively), which may have weakened their correlations.

## Limitations and remaining uncertainty

None of this resolves the uncertainty in the tumour names for `GSM5849890` and `GSM5849891`.

<!-- Notice an inconsistency in calling things by GSM or SRR. What’s going on here? -->

I intend to resolve this later, possibly by seeing which gene expression profile is more biologically plausible after finding out more about the specific tumours in question.

Another weakness is that I didn’t replicate the paper’s quality control of the reads.

## My learning

I like the idea of a bioinformatics toolbox for common tasks like downloading, indexing and aligning to genomes, but I found mine was quite fragile – it didn’t respect Murphy’s law.

<!-- Is this what it’s called? -->

Having to do my computing remotely was too much “stress” for my code, since remote computing introduces several potential points of failure, several of which I ran into!

<!-- Cloud computing? What even is HPC? -->

I have updated my toolbox in accordance with Murphy’s law, e.g. echo statements on progress everywhere, writing to temporary files and then copying to the intended file only when complete.

<!-- Other stuff I have forgotten? -->

I also just needed to generalise things a bit as I encountered new tools and new types and sources of data.
