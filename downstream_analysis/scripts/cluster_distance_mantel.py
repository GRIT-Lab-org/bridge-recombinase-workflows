"""
Cluster-level bRNA tree-edit distance, protein structural distance and their association.

Reproduces the distance matrices, the two UPGMA dendrograms and the Mantel test reported for
Extended Data Fig. 1 of the manuscript.

Inputs
    --consensus  final_clade_label_locarna_consensus.dbn
                 Three lines per cluster: ">Clade <ID>", consensus sequence, consensus structure
                 in dot-bracket notation. One entry per structural cluster (100 entries).
    --protein    protein_clade_distance.csv
                 Square cluster-by-cluster matrix of protein structural distance, defined as
                 1 minus the mean pairwise TM-score across member pairs. Row and column labels
                 are cluster identifiers.

Outputs (written to --outdir)
    cluster_pair_distances.csv   one row per unordered cluster pair, with both distances
    mantel_result.json           Pearson r, permutation P, Spearman rho, pair count, tree roots

Method
    bRNA distance   coarse-grained Shapiro tree representation of each consensus structure
                    (RNA.db_to_tree_string with STRUCTURE_TREE_SHAPIRO_WEIGHT), compared with
                    RNA.tree_edit_distance.
    clustering      average linkage (UPGMA) on each condensed distance matrix.
    association     Mantel test on the upper triangles, 9,999 label permutations of one matrix,
                    two-sided on the absolute Pearson correlation. Spearman rho is reported
                    alongside as a rank-based check.
"""
import argparse, json, os
import numpy as np, pandas as pd, RNA
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import squareform
from scipy.stats import pearsonr, spearmanr


def read_consensus(path):
    lines = open(path).read().splitlines()
    labels = [l[1:].replace("Clade ", "").strip() for l in lines[0::3]]
    return labels, lines[1::3], lines[2::3]


def tree_edit_matrix(structures):
    trees = [RNA.db_to_tree_string(s, RNA.STRUCTURE_TREE_SHAPIRO_WEIGHT) for s in structures]
    n = len(trees)
    D = np.zeros((n, n))
    for i in range(n):
        ti = RNA.make_tree(trees[i])
        for j in range(i + 1, n):
            D[i, j] = D[j, i] = RNA.tree_edit_distance(ti, RNA.make_tree(trees[j]))
    return D


def mantel(A, B, permutations=9999, seed=0):
    n = A.shape[0]
    iu = np.triu_indices(n, 1)
    a, b = A[iu], B[iu]
    r = pearsonr(a, b)[0]
    rng = np.random.default_rng(seed)
    count = 0
    for _ in range(permutations):
        p = rng.permutation(n)
        if abs(pearsonr(A[np.ix_(p, p)][iu], b)[0]) >= abs(r):
            count += 1
    return r, (count + 1) / (permutations + 1), spearmanr(a, b)[0], len(a)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--consensus", required=True)
    ap.add_argument("--protein", required=True)
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--permutations", type=int, default=9999)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    labels, _, structures = read_consensus(args.consensus)
    D = tree_edit_matrix(structures)
    prot = pd.read_csv(args.protein, index_col=0)
    missing = set(labels) - set(prot.index)
    if missing:
        raise SystemExit(f"clusters absent from the protein matrix: {sorted(missing)}")
    P = prot.loc[labels, labels].values

    Zp = linkage(squareform(P, checks=False), method="average")
    Zr = linkage(squareform(D, checks=False), method="average")
    r, p, rho, npairs = mantel(D, P, args.permutations)

    iu = np.triu_indices(len(labels), 1)
    pd.DataFrame({
        "cluster_1": [labels[i] for i in iu[0]],
        "cluster_2": [labels[j] for j in iu[1]],
        "protein_distance": P[iu],
        "bRNA_tree_edit_distance": D[iu],
        "bRNA_tree_edit_distance_normalised": (D / D.max())[iu],
    }).to_csv(os.path.join(args.outdir, "cluster_pair_distances.csv"), index=False)

    json.dump({
        "clusters": len(labels),
        "cluster_pairs": int(npairs),
        "mantel_pearson_r": round(float(r), 4),
        "mantel_permutation_P": round(float(p), 4),
        "spearman_rho": round(float(rho), 4),
        "permutations": args.permutations,
        "protein_dendrogram_root_height": round(float(Zp[-1, 2]), 4),
        "bRNA_dendrogram_root_height": round(float(Zr[-1, 2]), 2),
        "protein_leaf_order": dendrogram(Zp, labels=labels, no_plot=True)["ivl"],
        "bRNA_leaf_order": dendrogram(Zr, labels=labels, no_plot=True)["ivl"],
    }, open(os.path.join(args.outdir, "mantel_result.json"), "w"), indent=2)


if __name__ == "__main__":
    main()
