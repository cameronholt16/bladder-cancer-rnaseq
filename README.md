# Bladder Cancer RNA-seq Analysis

An ongoing attempt to reproduce parts of a published bladder cancer study using publicly available sequencing data.

- [Original paper](https://www.nature.com/articles/s41388-023-02662-1)
- [GEO dataset (GSE195768)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE195768)

## Progress

- [x] Reference genome preparation
- [x] RNA-seq alignment and gene quantification using STAR on an HPC cluster
- [x] Sample matching using gene expression correlations
- [ ] Replication of read quality control
- [ ] Downstream analysis

## Analysis

- [Sample matching report](docs/sample_matching.md)

![Sample matching heatmap](results/sample_matching/sample-matches.png)

## Repository structure

- `scripts/` – Makefile toolbox
- `sample_matching/` – Python scripts for sample matching and visualisation
- `results/` – Selected analysis results
- `docs/` – Analysis reports

## Status

Work in progress. Documentation and results are preliminary and subject to revision.
