"""Match GSE195768 STAR runs to the published raw count columns by expression."""

import argparse
import csv
import gzip
from pathlib import Path

import numpy as np


def gene_id(value):
    return value.split(".", 1)[0]  # remove the Ensembl version suffix


def published_counts(path):
    with gzip.open(path, "rt") as f:
        reader = csv.reader(f, delimiter="\t")
        labels = next(reader)[2:]
        if set(labels) != {f"Sample {i}" for i in range(1, 16)} or len(labels) != 15:
            raise ValueError("Expected the 15 GSE195768 raw count columns")
        ids, counts = [], []
        for row in reader:
            ids.append(gene_id(row[0]))
            counts.append(row[2:])
    if len(set(ids)) != len(ids):
        raise ValueError("Duplicate published gene IDs after removing version suffixes")
    return ids, labels, np.array(counts, dtype=np.int64)


def read_run(path, ids):
    genes = {}
    with path.open() as f:
        for line in f:
            gene, unstranded, forward, reverse = line.split()
            if gene.startswith("N_"):
                continue
            key = gene_id(gene)
            if key in genes:
                raise ValueError(f"{path}: duplicate gene {key}")
            genes[key] = (int(unstranded), int(forward), int(reverse))
    if genes.keys() != set(ids):
        raise ValueError(f"{path}: {len(set(ids) - genes.keys())} missing and "
                         f"{len(genes.keys() - set(ids))} extra gene IDs. Check annotation.")
    return np.array([genes[key] for key in ids], dtype=np.int64)


def log_cpm(counts):
    totals = counts.sum(axis=0)
    if np.any(totals == 0) or np.any(counts < 0):
        raise ValueError("Empty library or invalid counts")
    return np.log2(1 + counts * 1e6 / totals)


def unit_vectors(x):
    centred = x - x.mean(axis=0)
    lengths = np.linalg.norm(centred, axis=0)
    if np.any(lengths == 0):
        raise ValueError("A profile has zero variance")
    return centred / lengths


def correlations(query, reference):
    # fanciness in main plus this function is equivalent to the pearson coeff matrix between the columns of query and reference
    return unit_vectors(query).T @ unit_vectors(reference)


def simulate(raw, mask, reference):
    # Only tests loss of depth. No remapping, trimming or new biological samples.
    rng = np.random.default_rng(42)
    ref = unit_vectors(reference)
    margins = []
    correct = reciprocal = 0
    for _ in range(100):
        sample = np.column_stack([rng.multinomial(241394, x / x.sum()) for x in raw.T])
        scores = unit_vectors(log_cpm(sample)[mask]).T @ ref
        truth = np.arange(len(scores))
        hits = scores.argmax(axis=1) == truth
        correct += int(hits.sum())
        reciprocal += int((hits & (scores.argmax(axis=0) == truth)).sum())
        own = scores.diagonal().copy()
        np.fill_diagonal(scores, -np.inf)
        margins.extend(own - scores.max(axis=1))
    print("Simulation only. 100 draws per column at 241,394 counts each.")
    print(f"Correct best hits {correct}/1500. Reciprocal correct hits {reciprocal}/1500.")
    print(f"True minus best alternative r, median {np.median(margins):.4f}, min {min(margins):.4f}")


def match(folder, out, ids, labels, mask, reference):
    runs = [f"SRR{i}" for i in range(17832715, 17832730)]
    profiles = []
    for run in runs:
        files = list(folder.rglob(f"{run}_1M.star.ReadsPerGene.out.tab"))
        files = [p for p in files if not any(x.startswith(".") for x in p.relative_to(folder).parts)]
        if len(files) != 1:
            raise ValueError(f"Expected one finished count file for {run}, found {len(files)}")
        profiles.append(read_run(files[0], ids))
    counts = np.stack(profiles, axis=1)
    query = log_cpm(counts[:, :, 1])[mask]  # STAR column 3, chosen from the pilot
    scores = correlations(query, reference)
    unstranded = correlations(log_cpm(counts[:, :, 0])[mask], reference)
    # Check whether the winner depends on the particular genes included.
    halves = np.array_split(np.random.default_rng(42).permutation(len(reference)), 2)
    checks = [correlations(query[h], reference[h]).argmax(axis=1) for h in halves]
    out.mkdir(parents=True, exist_ok=True)
    with (out / "correlations.tsv").open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["run"] + labels)
        for run, row in zip(runs, scores):
            writer.writerow([run] + [f"{v:.6f}" for v in row])
    with (out / "candidates.tsv").open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["run", "candidate", "r", "runner_up", "r_gap", "reciprocal",
                         "column_gap", "unstranded_best", "half_A_best", "half_B_best",
                         "unstranded_total", "forward_total", "reverse_total"])
        for i, row in enumerate(scores):
            first, second = np.argsort(-row)[:2]
            gap = row[first] - row[second]
            col_gap = row[first] - np.delete(scores[:, first], i).max()
            mutual = gap > 0 and col_gap > 0
            writer.writerow([runs[i], labels[first], f"{row[first]:.6f}", labels[second],
                             f"{gap:.6f}", "yes" if mutual else "no", f"{col_gap:.6f}",
                             labels[unstranded[i].argmax()], labels[checks[0][i]],
                             labels[checks[1][i]], *counts[:, i, :].sum(axis=0)])
    print((out / "candidates.tsv").read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument("published", type=Path)
    parser.add_argument("folder", type=Path, nargs="?")
    parser.add_argument("--out", type=Path, default=Path("matching"))
    parser.add_argument("--simulate", action="store_true")
    args = parser.parse_args()
    if args.simulate == (args.folder is not None):
        parser.error("Provide either the STAR results folder or --simulate")
    ids, labels, raw = published_counts(args.published)
    ref = log_cpm(raw)
    mask = (ref >= 1).sum(axis=1) >= 3  # at least 1 CPM in at least 3 published samples, bioinformatics is maybe more art than science around here
    print(f"Using {mask.sum()} of {len(ids)} reference genes.")
    if args.simulate:
        simulate(raw, mask, ref[mask])
    else:
        match(args.folder, args.out, ids, labels, mask, ref[mask])


if __name__ == "__main__":
    main()
