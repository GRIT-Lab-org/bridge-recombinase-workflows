#!/usr/bin/env python3
"""Extended Data Fig. 1: sequence covariation and structural independence.

Four panels on one A4 page.

    a  protein and bRNA sequence distances, matched heatmaps with their own
       average-linkage dendrograms and lines connecting the same cluster
    b  the same display for protein structural distance and bRNA tree-edit
       distance
    c  protein against bRNA sequence distance over the 4,950 cluster pairs
    d  protein structural against bRNA tree-edit distance over the same pairs

Cluster identifiers are omitted from the connecting lines because 100 labels
cannot be set above 3 pt at this panel height; the standalone tanglegram
retains them.

Usage
-----
python scripts/extended_data_fig1.py --out example_output
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import RNA
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import squareform
from scipy.stats import pearsonr

CONNECTOR = "#6E8FD0"
POINT = "#4C6EB1"
BRANCH = "#3A3A3A"


def read_consensus(path):
    lines = open(path).read().splitlines()
    labels = [line[1:].replace("Clade ", "").strip() for line in lines[0::3]]
    return labels, lines[2::3]


def tree_edit_matrix(structures):
    trees = [RNA.db_to_tree_string(s, RNA.STRUCTURE_TREE_SHAPIRO_WEIGHT)
             for s in structures]
    n = len(trees)
    out = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            value = RNA.tree_edit_distance(RNA.make_tree(trees[i]),
                                           RNA.make_tree(trees[j]))
            out[i, j] = out[j, i] = value
    return out


def symmetrise(matrix):
    matrix = (matrix + matrix.T) / 2
    np.fill_diagonal(matrix, 0.0)
    return matrix


def mantel(a, b, n_perm=9999, seed=0):
    size = a.shape[0]
    iu = np.triu_indices(size, 1)
    observed = pearsonr(a[iu], b[iu])[0]
    rng = np.random.default_rng(seed)
    count = 0
    for _ in range(n_perm):
        perm = rng.permutation(size)
        count += abs(pearsonr(a[np.ix_(perm, perm)][iu], b[iu])[0]) >= abs(observed)
    return observed, (count + 1) / (n_perm + 1)


def tanglegram(fig, y0, height, link_a, link_b, matrix_a, matrix_b,
               label_a, label_b, labels):
    order_a = dendrogram(link_a, no_plot=True)["leaves"]
    order_b = dendrogram(link_b, no_plot=True)["leaves"]
    ax_a = fig.add_axes([0.060, y0, 0.285, height])
    ax_da = fig.add_axes([0.349, y0, 0.068, height])
    ax_gap = fig.add_axes([0.419, y0, 0.126, height])
    ax_db = fig.add_axes([0.547, y0, 0.068, height])
    ax_b = fig.add_axes([0.619, y0, 0.285, height])

    image_a = ax_a.imshow(matrix_a[np.ix_(order_a, order_a)], cmap="viridis",
                          aspect="auto", interpolation="nearest")
    image_b = ax_b.imshow(matrix_b[np.ix_(order_b, order_b)], cmap="viridis",
                          aspect="auto", interpolation="nearest")
    for ax in (ax_a, ax_b):
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_linewidth(0.5)

    dendrogram(link_a, orientation="left", no_labels=True, ax=ax_da,
               color_threshold=0, above_threshold_color=BRANCH)
    dendrogram(link_b, orientation="right", no_labels=True, ax=ax_db,
               color_threshold=0, above_threshold_color=BRANCH)
    for ax in (ax_da, ax_db):
        ax.invert_yaxis()
        ax.set_yticks([])
        ax.tick_params(labelsize=6, pad=1)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_xlabel("Cluster distance", fontsize=6.5, labelpad=0.5)
    ax_da.invert_xaxis()

    pos_a = {labels[v]: k + 0.5 for k, v in enumerate(order_a)}
    pos_b = {labels[v]: k + 0.5 for k, v in enumerate(order_b)}
    ax_gap.set_xlim(0, 1)
    ax_gap.set_ylim(len(labels), 0)
    ax_gap.axis("off")
    for name in labels:
        ax_gap.plot([0.05, 0.95], [pos_a[name], pos_b[name]],
                    color=CONNECTOR, lw=0.3, alpha=0.75)

    for x0, image, text in ((0.060, image_a, label_a), (0.619, image_b, label_b)):
        cax = fig.add_axes([x0, y0 - 0.046, 0.285, 0.009])
        bar = fig.colorbar(image, cax=cax, orientation="horizontal")
        bar.ax.tick_params(labelsize=6, pad=1)
        bar.set_label(text, fontsize=7, labelpad=1)
        bar.outline.set_linewidth(0.5)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--protein-structure", default="data/protein_clade_distance.csv")
    parser.add_argument("--protein-sequence",
                        default="data/clade_level/clade_protein_sequence_identity_100.csv")
    parser.add_argument("--rna-sequence",
                        default="data/clade_level/clade_bRNA_sequence_identity_100.csv")
    parser.add_argument("--consensus",
                        default="data/final_clade_label_locarna_consensus.dbn")
    parser.add_argument("--out", default="example_output")
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)

    labels, structures = read_consensus(args.consensus)
    rna_structure = symmetrise(tree_edit_matrix(structures))
    protein_structure = symmetrise(
        pd.read_csv(args.protein_structure, index_col=0).loc[labels, labels].to_numpy(float))
    protein_sequence = symmetrise(
        1 - pd.read_csv(args.protein_sequence, index_col=0).loc[labels, labels].to_numpy(float) / 100)
    rna_sequence = symmetrise(
        1 - pd.read_csv(args.rna_sequence, index_col=0).loc[labels, labels].to_numpy(float) / 100)

    link = {name: linkage(squareform(matrix, checks=False), method="average")
            for name, matrix in (("ps", protein_sequence), ("rs", rna_sequence),
                                 ("pt", protein_structure), ("rt", rna_structure))}
    r_seq, p_seq = mantel(protein_sequence, rna_sequence)
    r_str, p_str = mantel(protein_structure, rna_structure)

    plt.rcParams.update({"font.family": "sans-serif",
                         "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                         "svg.fonttype": "none",
                         "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(8.27, 11.69))
    tanglegram(fig, 0.665, 0.295, link["ps"], link["rs"],
               protein_sequence, rna_sequence,
               "Protein sequence distance (1 - identity)",
               "bRNA sequence distance (1 - identity)", labels)
    tanglegram(fig, 0.300, 0.295, link["pt"], link["rt"],
               protein_structure, rna_structure,
               "Protein structural distance (1 - mean TM-score)",
               "bRNA tree-edit distance", labels)

    iu = np.triu_indices(len(labels), 1)
    panels = ((0.105, protein_sequence[iu], rna_sequence[iu],
               "Protein sequence distance (1 - identity)",
               "bRNA sequence distance\n(1 - identity)", r_seq, p_seq),
              (0.595, protein_structure[iu], rna_structure[iu],
               "Protein structural distance (1 - mean TM-score)",
               "bRNA tree-edit\ndistance", r_str, p_str))
    for x0, x_values, y_values, xlabel, ylabel, r, p in panels:
        ax = fig.add_axes([x0, 0.055, 0.305, 0.140])
        ax.scatter(x_values, y_values, s=3, color=POINT, alpha=0.22,
                   edgecolor="none", rasterized=True)
        ax.set_xlabel(xlabel, fontsize=7.5)
        ax.set_ylabel(ylabel, fontsize=7.5)
        ax.tick_params(labelsize=7)
        ax.text(0.97, 0.97, f"r = {r:.3f}\nP = {p:.4f}", transform=ax.transAxes,
                ha="right", va="top", fontsize=7)

    for x, y, letter in ((0.022, 0.975, "a"), (0.022, 0.604, "b"),
                         (0.022, 0.212, "c"), (0.512, 0.212, "d")):
        fig.text(x, y, letter, fontsize=11, fontweight="bold", va="center")

    fig.savefig(os.path.join(args.out, "extended_data_fig1.png"), dpi=300)
    fig.savefig(os.path.join(args.out, "extended_data_fig1.svg"))
    print(f"sequence   r = {r_seq:.3f}  P = {p_seq:.4f}")
    print(f"structure  r = {r_str:.3f}  P = {p_str:.4f}")


if __name__ == "__main__":
    main()
