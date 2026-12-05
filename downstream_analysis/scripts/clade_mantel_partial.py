#!/usr/bin/env python3
"""Mantel and partial Mantel tests between recombinase and bRNA distances.

Four comparisons are run over the 4,950 pairs of the 100 clusters: protein
sequence against bRNA sequence, protein sequence against bRNA structure,
protein structure against bRNA sequence, and protein structure against bRNA
structure.

Shared host phylogeny is controlled for with a partial Mantel test in which the
covariate is the Bray-Curtis distance between the host-taxon composition vectors
of the two clusters. As an independent check, cluster pairs sharing no host
taxon are analysed separately.

Host taxonomy is read from the recombinase table (columns recombinase_id and
taxonomy), or a precomputed
Bray-Curtis matrix is supplied under data/clade_level so the test can be rerun
without it.

Usage
-----
python scripts/clade_mantel_partial.py --out example_output
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
import RNA
from scipy.stats import pearsonr, spearmanr

N_PERM_MANTEL = 9999
N_PERM_PARTIAL = 999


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


def mantel(a, b, n_perm=N_PERM_MANTEL, seed=0):
    size = a.shape[0]
    iu = np.triu_indices(size, 1)
    observed = pearsonr(a[iu], b[iu])[0]
    rng = np.random.default_rng(seed)
    count = 0
    for _ in range(n_perm):
        perm = rng.permutation(size)
        count += abs(pearsonr(a[np.ix_(perm, perm)][iu], b[iu])[0]) >= abs(observed)
    return observed, (count + 1) / (n_perm + 1), spearmanr(a[iu], b[iu])[0]


def partial_r(a, b, c, iu):
    r_ab = pearsonr(a[iu], b[iu])[0]
    r_ac = pearsonr(a[iu], c[iu])[0]
    r_bc = pearsonr(b[iu], c[iu])[0]
    return (r_ab - r_ac * r_bc) / np.sqrt((1 - r_ac ** 2) * (1 - r_bc ** 2))


def partial_mantel(a, b, c, n_perm=N_PERM_PARTIAL, seed=0):
    size = a.shape[0]
    iu = np.triu_indices(size, 1)
    observed = partial_r(a, b, c, iu)
    rng = np.random.default_rng(seed)
    count = 0
    for _ in range(n_perm):
        perm = rng.permutation(size)
        count += abs(partial_r(a[np.ix_(perm, perm)], b, c, iu)) >= abs(observed)
    return observed, (count + 1) / (n_perm + 1)


def build_taxonomy(table_path, membership_path, labels):
    """Bray-Curtis distance between cluster host-taxon composition vectors."""
    if table_path.lower().endswith((".xlsx", ".xls")):
        table = pd.read_excel(table_path)
    else:
        table = pd.read_csv(table_path)
    membership = pd.read_csv(membership_path)
    lookup = {}
    for _, row in membership.iterrows():
        for token in str(row.IS_ids).split():
            lookup[token] = row.clade
    table = table.copy()
    table["clade"] = table.recombinase_id.astype(str).map(lookup)
    table = table.dropna(subset=["clade", "taxonomy"])

    counts = pd.crosstab(table.clade, table.taxonomy).reindex(labels).fillna(0)
    values = counts.to_numpy(float)
    fractions = values / values.sum(axis=1, keepdims=True)
    size = len(labels)
    bray = np.zeros((size, size))
    for i in range(size):
        for j in range(i + 1, size):
            bray[i, j] = bray[j, i] = np.abs(fractions[i] - fractions[j]).sum() / 2
    presence = (values > 0).astype(int)
    return bray, presence @ presence.T


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--protein-structure", default="data/protein_clade_distance.csv")
    parser.add_argument("--protein-sequence",
                        default="data/clade_level/clade_protein_sequence_identity_100.csv")
    parser.add_argument("--rna-sequence",
                        default="data/clade_level/clade_bRNA_sequence_identity_100.csv")
    parser.add_argument("--consensus",
                        default="data/final_clade_label_locarna_consensus.dbn")
    parser.add_argument("--taxonomy",
                        default="data/clade_level/clade_taxonomic_braycurtis.csv")
    parser.add_argument("--taxonomy-table", default=None,
                        help="recombinase table with recombinase_id and taxonomy "
                             "columns; rebuilds the Bray-Curtis matrix and runs "
                             "the shared-taxon stratification")
    parser.add_argument("--membership", default="data/clade_membership.csv")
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
    shared = None
    if args.taxonomy_table:
        taxonomy, shared = build_taxonomy(args.taxonomy_table, args.membership, labels)
        pd.DataFrame(taxonomy, index=labels, columns=labels).round(4).to_csv(
            os.path.join(args.out, "clade_taxonomic_braycurtis.csv"))
    else:
        taxonomy = symmetrise(
            pd.read_csv(args.taxonomy, index_col=0).loc[labels, labels].to_numpy(float))

    comparisons = [
        ("protein sequence vs bRNA sequence", protein_sequence, rna_sequence),
        ("protein sequence vs bRNA structure", protein_sequence, rna_structure),
        ("protein structure vs bRNA sequence", protein_structure, rna_sequence),
        ("protein structure vs bRNA structure", protein_structure, rna_structure),
    ]
    rows = []
    for name, a, b in comparisons:
        r, p, rho = mantel(a, b)
        pr, pp = partial_mantel(a, b, taxonomy)
        rows.append({"comparison": name, "pairs": a.shape[0] * (a.shape[0] - 1) // 2,
                     "pearson_r": round(r, 3), "mantel_P": round(p, 4),
                     "spearman_rho": round(rho, 3),
                     "partial_r_given_taxonomy": round(pr, 3),
                     "partial_P": round(pp, 4)})
    table = pd.DataFrame(rows)
    table.to_csv(os.path.join(args.out, "clade_mantel_four_comparisons.csv"), index=False)

    if shared is not None:
        iu = np.triu_indices(len(labels), 1)
        no_overlap = shared[iu] == 0
        for name, a, b in comparisons:
            r_none = pearsonr(a[iu][no_overlap], b[iu][no_overlap])[0]
            r_some = pearsonr(a[iu][~no_overlap], b[iu][~no_overlap])[0]
            rows.append({"comparison": name + " (pairs sharing no host taxon)",
                         "pairs": int(no_overlap.sum()),
                         "pearson_r": round(r_none, 3)})
            rows.append({"comparison": name + " (pairs sharing a host taxon)",
                         "pairs": int((~no_overlap).sum()),
                         "pearson_r": round(r_some, 3)})

    print(table.to_string(index=False))
    with open(os.path.join(args.out, "clade_mantel_result.json"), "w") as handle:
        json.dump(rows, handle, indent=2)


if __name__ == "__main__":
    main()
