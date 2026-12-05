#!/usr/bin/env python3
"""Cluster-level sequence distance matrices for recombinases and consensus bRNAs.

Protein identity is computed from global BLOSUM62 alignments of a fixed random
sample of members per cluster, then averaged over all member pairs so that the
definition matches the structural distance (mean over member pairs).

Consensus bRNA identity is computed from global Needleman-Wunsch alignments of
the 100 cluster consensus sequences.

Provide recombinase amino acid sequences as input
(see MISSING_FILES.md). Supply them with --sequences as a table containing the
columns recombinase_id and recombinase_aaseq.

Usage
-----
python scripts/clade_sequence_distances.py \
    --sequences recombinase_sequences.xlsx \
    --membership data/clade_membership.csv \
    --consensus data/final_clade_label_locarna_consensus.dbn \
    --out data/clade_level
"""
import argparse
import multiprocessing as mp
import os

import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner, substitution_matrices

N_PER_CLUSTER = 10
SEED = 1

_aligner = None


def _protein_aligner():
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    return aligner


def _nucleic_aligner():
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 1
    aligner.mismatch_score = 0
    aligner.open_gap_score = -2
    aligner.extend_gap_score = -0.5
    return aligner


def percent_identity(aligner, a, b):
    """Identical positions divided by the number of aligned columns without gaps."""
    alignment = aligner.align(a, b)[0]
    top, bottom = alignment[0], alignment[1]
    columns = [(x, y) for x, y in zip(top, bottom) if x != "-" and y != "-"]
    if not columns:
        return 0.0
    return 100.0 * sum(1 for x, y in columns if x == y) / len(columns)


def _init_worker(sequences):
    global _aligner, _sequences
    _aligner = _protein_aligner()
    _sequences = sequences


def _row(i):
    n = len(_sequences)
    out = np.zeros(n)
    for j in range(i + 1, n):
        out[j] = percent_identity(_aligner, _sequences[i], _sequences[j])
    return i, out


def read_consensus(path):
    lines = open(path).read().splitlines()
    labels = [line[1:].replace("Clade ", "").strip() for line in lines[0::3]]
    return labels, lines[1::3]


def member_ids(membership):
    mapping = {}
    for _, row in membership.iterrows():
        for token in str(row.IS_ids).split():
            mapping[token] = row.clade
    return mapping


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sequences", required=True)
    parser.add_argument("--membership", default="data/clade_membership.csv")
    parser.add_argument("--consensus",
                        default="data/final_clade_label_locarna_consensus.dbn")
    parser.add_argument("--out", default="data/clade_level")
    parser.add_argument("--processes", type=int, default=max(1, os.cpu_count() - 2))
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)

    labels, consensus_sequences = read_consensus(args.consensus)
    membership = pd.read_csv(args.membership)
    lookup = member_ids(membership)

    # ---- consensus bRNA sequence identity -------------------------------
    aligner = _nucleic_aligner()
    n = len(labels)
    rna = np.full((n, n), 100.0)
    for i in range(n):
        for j in range(i + 1, n):
            value = percent_identity(aligner, consensus_sequences[i],
                                     consensus_sequences[j])
            rna[i, j] = rna[j, i] = value
    pd.DataFrame(rna, index=labels, columns=labels).round(4).to_csv(
        os.path.join(args.out, "clade_bRNA_sequence_identity_100.csv"))

    # ---- recombinase sequence identity ----------------------------------
    if args.sequences.lower().endswith((".xlsx", ".xls")):
        table = pd.read_excel(args.sequences)
    else:
        table = pd.read_csv(args.sequences)
    table["clade"] = table.recombinase_id.astype(str).map(lookup)
    table = table.dropna(subset=["clade"])

    sample = (table.groupby("clade", group_keys=False)
                   .apply(lambda g: g.sample(min(N_PER_CLUSTER, len(g)),
                                             random_state=SEED))
                   .reset_index(drop=True))
    sequences = sample.recombinase_aaseq.tolist()
    clades = sample.clade.to_numpy()
    sample[["recombinase_id", "clade"]].to_csv(
        os.path.join(args.out, "clade_sampled_members_seed1.csv"), index=False)

    size = len(sequences)
    identity = np.zeros((size, size))
    with mp.Pool(args.processes, initializer=_init_worker,
                 initargs=(sequences,)) as pool:
        for i, row in pool.imap_unordered(_row, range(size), chunksize=4):
            identity[i, i + 1:] = row[i + 1:]
    identity = identity + identity.T
    np.fill_diagonal(identity, 100.0)

    protein = np.zeros((n, n))
    for i, a in enumerate(labels):
        rows = np.where(clades == a)[0]
        for j, b in enumerate(labels):
            if i > j:
                continue
            cols = np.where(clades == b)[0]
            block = identity[np.ix_(rows, cols)]
            if i == j:
                mask = ~np.eye(len(rows), dtype=bool)
                value = float(np.nanmean(block[mask])) if len(rows) > 1 else 100.0
            else:
                value = float(block.mean())
            protein[i, j] = protein[j, i] = value
    pd.DataFrame(protein, index=labels, columns=labels).round(4).to_csv(
        os.path.join(args.out, "clade_protein_sequence_identity_100.csv"))

    print(f"proteins aligned: {size} ({size * (size - 1) // 2} pairs)")
    print("protein cluster identity range: "
          f"{protein[np.triu_indices(n, 1)].min():.1f} - "
          f"{protein[np.triu_indices(n, 1)].max():.1f}")
    print("bRNA cluster identity range: "
          f"{rna[np.triu_indices(n, 1)].min():.1f} - "
          f"{rna[np.triu_indices(n, 1)].max():.1f}")


if __name__ == "__main__":
    main()
