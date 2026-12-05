#!/usr/bin/env python3
"""Extended Data Fig. 3: sequence and structural comparison of five systems.

Eight panels on one A4 page for ISCro4, IS621 and the three validated
recombinases, and for their cognate wild-type bridge RNAs.

    a,b  protein sequence identity and protein structural distance
    c,d  principal coordinate analysis of the two protein distance matrices
    e,f  bRNA sequence identity and bRNA tree-edit distance
    g,h  principal coordinate analysis of the two bRNA distance matrices

Distances are 1 minus fractional identity for sequence, 1 minus mean TM-score
for protein structure, and the untransformed Shapiro tree-edit distance for
bRNA structure. Each structural configuration is rotated onto the corresponding
sequence configuration by orthogonal Procrustes transformation; rotation and
reflection only, so within-panel distances are unchanged. The two axes of a
panel carry different units from those of another panel and are not comparable
across panels.

Usage
-----
python scripts/fivesystem_sequence_structure.py --out example_output
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator

NAMES = ["ISCro4", "bRec1216", "bRec1861", "bRec4521", "IS621"]
RNA_NAMES = ["bRNACro4", "bRNA1216", "bRNA1861", "bRNA4521", "bRNA621"]
COLOUR = {"ISCro4": "#1b4f9c", "IS621": "#5b9bd5", "bRec1861": "#c0392b",
          "bRec1216": "#e08a1e", "bRec4521": "#2e8b57"}
OFFSET = [(0.10, 0.10), (-0.13, 0.10), (0.00, -0.15), (0.12, -0.09), (-0.14, -0.11)]


def pcoa(distances):
    """Classical multidimensional scaling of a distance matrix."""
    n = distances.shape[0]
    centring = np.eye(n) - np.ones((n, n)) / n
    gram = -0.5 * centring @ (distances ** 2) @ centring
    values, vectors = np.linalg.eigh(gram)
    order = np.argsort(values)[::-1]
    values, vectors = values[order], vectors[:, order]
    positive = np.clip(values, 0, None)
    return vectors[:, :2] * np.sqrt(positive[:2]), positive


def procrustes(reference, configuration):
    ref = reference - reference.mean(0)
    cfg = configuration - configuration.mean(0)
    u, _, vt = np.linalg.svd(cfg.T @ ref)
    return cfg @ (u @ vt) + reference.mean(0)


def variance(positive):
    return 100 * positive[0] / positive.sum(), 100 * positive[1] / positive.sum()


def heatmap(fig, box, matrix, cmap, title, fmt, labels):
    ax = fig.add_axes(box)
    cax = fig.add_axes([box[0] + box[2] + 0.014, box[1], 0.012, box[3]])
    image = ax.imshow(matrix, cmap=cmap, aspect="equal")
    ax.set_xticks(range(len(labels)))
    ax.set_yticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=90, fontsize=6.5)
    ax.set_yticklabels(labels, fontsize=6.5)
    ax.tick_params(length=2, pad=1)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.5)
    low, high = matrix.min(), matrix.max()
    for i in range(len(labels)):
        for j in range(len(labels)):
            value = matrix[i, j]
            scaled = (value - low) / (high - low + 1e-12)
            dark = scaled < 0.45 if cmap.endswith("_r") else scaled > 0.55
            ax.text(j, i, fmt.format(value), ha="center", va="center",
                    fontsize=6, color="white" if dark else "#1a1a1a")
    bar = fig.colorbar(image, cax=cax)
    bar.ax.tick_params(labelsize=6, length=2, pad=1)
    bar.outline.set_linewidth(0.5)
    ax.set_title(title, fontsize=8, pad=3)


def ordination(fig, box, coordinates, title, explained, labels, colours):
    ax = fig.add_axes(box)
    span_x = float(np.ptp(coordinates[:, 0]))
    span_y = float(np.ptp(coordinates[:, 1]))
    for i, name in enumerate(labels):
        ax.scatter(coordinates[i, 0], coordinates[i, 1], s=46,
                   color=colours[name], zorder=3, edgecolor="white", linewidth=0.8)
    for i, name in enumerate(labels):
        dx, dy = OFFSET[i]
        ax.annotate(name, (coordinates[i, 0], coordinates[i, 1]),
                    xytext=(coordinates[i, 0] + dx * span_x,
                            coordinates[i, 1] + dy * span_y),
                    color=colours[name], fontsize=6.8, ha="left", va="center")
    ax.set_xlabel(f"PCo 1 ({explained[0]:.1f}%)", fontsize=7.5)
    ax.set_ylabel(f"PCo 2 ({explained[1]:.1f}%)", fontsize=7.5)
    ax.set_title(title, fontsize=8, pad=3)
    ax.margins(0.30)
    ax.tick_params(labelsize=6.8, length=2, pad=1)
    ax.xaxis.set_major_locator(MaxNLocator(4))
    ax.yaxis.set_major_locator(MaxNLocator(4))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--protein-identity",
                        default="data/five_system/sequence_identity_matrix_5x5.xlsx")
    parser.add_argument("--pair-distances",
                        default="example_output/fivesystem_pair_distances.csv")
    parser.add_argument("--rna-identity",
                        default="data/five_system/bRNA_sequence_identity_5x5.csv")
    parser.add_argument("--rna-treeedit",
                        default="data/five_system/bRNA_tree_edit_distance_5x5.csv")
    parser.add_argument("--out", default="example_output")
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)

    rename = {"IS622": "ISCro4", "1216": "bRec1216", "1861": "bRec1861",
              "4521": "bRec4521", "IS621": "IS621"}
    identity_table = pd.read_excel(args.protein_identity, index_col=0)
    identity_table.index = [rename[str(i)] for i in identity_table.index]
    identity_table.columns = [rename[str(c)] for c in identity_table.columns]
    protein_identity = identity_table.loc[NAMES, NAMES].to_numpy(float)

    rna_identity = pd.read_csv(args.rna_identity, index_col=0).loc[NAMES, NAMES].to_numpy(float)
    rna_treeedit = pd.read_csv(args.rna_treeedit, index_col=0).loc[NAMES, NAMES].to_numpy(float)

    pairs = pd.read_csv(args.pair_distances)
    protein_structure = np.zeros((5, 5))
    for _, row in pairs.iterrows():
        a, b = row["pair"].split(" vs ")
        i, j = NAMES.index(a), NAMES.index(b)
        protein_structure[i, j] = protein_structure[j, i] = row.protein_structural_distance

    protein_sequence = (100 - protein_identity) / 100
    rna_sequence = (100 - rna_identity) / 100
    for matrix in (protein_sequence, rna_sequence):
        np.fill_diagonal(matrix, 0.0)

    coords = {}
    coords["ps"], var_ps = pcoa(protein_sequence)
    coords["pt"], var_pt = pcoa(protein_structure)
    coords["rs"], var_rs = pcoa(rna_sequence)
    coords["rt"], var_rt = pcoa(rna_treeedit)
    coords["pt"] = procrustes(coords["ps"], coords["pt"])
    coords["rt"] = procrustes(coords["rs"], coords["rt"])

    plt.rcParams.update({"font.family": "sans-serif",
                         "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                         "font.size": 8, "svg.fonttype": "none",
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.7})
    rna_colour = {r: COLOUR[p] for r, p in zip(RNA_NAMES, NAMES)}
    fig = plt.figure(figsize=(8.27, 11.69))
    row_height, heat_width, pcoa_width = 0.1745, 0.2467, 0.340
    hx1, hx2, px1, px2 = 0.147, 0.607, 0.100, 0.560
    rows = {"h1": 0.7845, "p1": 0.540, "h2": 0.3195, "p2": 0.075}

    heatmap(fig, [hx1, rows["h1"], heat_width, row_height], protein_identity,
            "Blues", "Protein sequence identity (%)", "{:.2f}", NAMES)
    heatmap(fig, [hx2, rows["h1"], heat_width, row_height], protein_structure,
            "Blues_r", "Protein distance (1 - mean TM-score)", "{:.3f}", NAMES)
    ordination(fig, [px1, rows["p1"], pcoa_width, row_height], coords["ps"],
               "Protein sequence space", variance(var_ps), NAMES, COLOUR)
    ordination(fig, [px2, rows["p1"], pcoa_width, row_height], coords["pt"],
               "Protein structural space", variance(var_pt), NAMES, COLOUR)
    heatmap(fig, [hx1, rows["h2"], heat_width, row_height], rna_identity,
            "Blues", "bRNA sequence identity (%)", "{:.2f}", RNA_NAMES)
    heatmap(fig, [hx2, rows["h2"], heat_width, row_height], rna_treeedit,
            "Blues_r", "bRNA distance (tree-edit)", "{:.0f}", RNA_NAMES)
    ordination(fig, [px1, rows["p2"], pcoa_width, row_height], coords["rs"],
               "bRNA sequence space", variance(var_rs), RNA_NAMES, rna_colour)
    ordination(fig, [px2, rows["p2"], pcoa_width, row_height], coords["rt"],
               "bRNA structural space", variance(var_rt), RNA_NAMES, rna_colour)

    for x, y, letter in ((0.030, 0.972, "a"), (0.500, 0.972, "b"),
                         (0.030, 0.728, "c"), (0.500, 0.728, "d"),
                         (0.030, 0.507, "e"), (0.500, 0.507, "f"),
                         (0.030, 0.263, "g"), (0.500, 0.263, "h")):
        fig.text(x, y, letter, fontsize=10, fontweight="bold", va="center")

    fig.savefig(os.path.join(args.out, "extended_data_fig3.png"), dpi=300)
    fig.savefig(os.path.join(args.out, "extended_data_fig3.svg"))
    for name, explained in (("protein sequence", var_ps), ("protein structure", var_pt),
                            ("bRNA sequence", var_rs), ("bRNA structure", var_rt)):
        first, second = variance(explained)
        print(f"{name:18s} PCo1 {first:5.1f}%  PCo2 {second:5.1f}%")


if __name__ == "__main__":
    main()
