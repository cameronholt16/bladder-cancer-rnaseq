"""Plot the GSE195768 pilot correlations produced by match_runs.py."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # Save a PNG even without a graphical desktop.
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
import numpy as np


def read_matrix(path):
    # Read columns in numerical order, even if the TSV header is rearranged.
    samples = [f"Sample {i}" for i in range(1, 16)]
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    runs = np.array([row["run"] for row in rows])
    scores = np.array([[float(row[s]) for s in samples] for row in rows])
    if len(rows) != 15 or len(set(runs)) != 15:
        raise ValueError("Expected 15 distinct sequencing runs.")
    if not np.isfinite(scores).all() or np.any(abs(scores) > 1):
        raise ValueError("Expected correlations between -1 and 1.")

    # Sort runs by the position of their highest correlation.
    order = np.argsort(scores.argmax(axis=1), kind="stable")
    return runs[order], scores[order]


def plot(runs, scores, output):
    ink = "#142f42"
    fig = plt.figure(figsize=(10.5, 8.5))
    ax = fig.add_axes([.245, .15, .685, .69])
    fig.text(.032, .94, "Matching tumour RNA-seq runs to published samples",
             fontsize=19, weight="bold", color=ink)
    # These details describe the original pilot and aren't stored in the TSV.
    fig.text(.033, .898, "GSE195768    /    Pearson correlation across 21,495 genes"
             "    /    One million read pairs per run", fontsize=12, color="#426076")

    colours = ["#f2f6f7", "#c5e0dc", "#68b8af", "#197a80", "#072e50"]
    cmap = LinearSegmentedColormap.from_list("teal", colours)
    image = ax.imshow(scores, cmap=cmap, aspect="auto",
                      vmin=min(.4, scores.min()), vmax=max(.95, scores.max()))
    ax.set_xticks(range(15), range(1, 16))
    ax.xaxis.tick_top()
    ax.set_yticks(range(15), runs)
    ax.tick_params(length=0, labelsize=11, colors=ink, pad=7)
    ax.set_xlabel("Published sample number", fontsize=12, color=ink, labelpad=9)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for edge in np.arange(.5, 14):
        ax.axhline(edge, color="white", lw=.65)
        ax.axvline(edge, color="white", lw=.65)

    # Mark actual row maxima, including ties. No diagonal is assumed.
    for i, row in enumerate(scores):
        for j in np.flatnonzero(row == row.max()):
            box = Rectangle((j - .46, i - .46), .92, .92, fill=False,
                            edgecolor="#ed9012", lw=2.2)
            ax.add_patch(box)
            ax.text(j, i, f"{row[j]:.2f}", ha="center", va="center",
                    color="white" if image.norm(row[j]) > .72 else ink,
                    fontsize=10, weight="bold")

    fig.text(.035, .05, "Orange boxes mark each run’s highest correlation.",
             color=ink, fontsize=11)
    bar = fig.colorbar(image, cax=fig.add_axes([.59, .055, .34, .015]),
                       orientation="horizontal", ticks=np.linspace(*image.get_clim(), 6))
    bar.outline.set_visible(False)
    fig.savefig(output, dpi=190, bbox_inches="tight", pad_inches=.2)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix", type=Path, nargs="?", default=Path("correlations.tsv"))
    args = parser.parse_args()
    runs, scores = read_matrix(args.matrix)
    output = args.matrix.with_name("sample-matches.png")
    plot(runs, scores, output)
    print(f"Saved {output}")
