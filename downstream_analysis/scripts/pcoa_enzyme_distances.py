"""
Two-dimensional representation of pairwise sequence and structural distances between recombinases.

Principal coordinate analysis (classical multidimensional scaling) of two distance matrices,
with the two configurations aligned to each other by rotation and reflection only.

Inputs
    --identity   square matrix of pairwise amino acid identity in percent
    --tm         square matrix of pairwise TM-scores
    (both as CSV with matching row and column labels)

Outputs
    pcoa_coordinates.csv   per enzyme, the first two coordinates in each space
    pcoa_quality.json      eigenvalues, variation explained per axis, Kruskal stress,
                           and the largest discrepancy between input and recovered distance

Notes
    Sequence distance is 1 minus identity expressed as a fraction; structural distance is
    1 minus the TM-score. Neither is guaranteed to be Euclidean, so small negative eigenvalues
    can appear; the percentage of variation per axis is computed against the sum of the
    positive eigenvalues, which is the usual convention. Scale is never adjusted during the
    alignment step, so within-panel distances remain comparable to the input.
"""
import argparse, json, os
import numpy as np, pandas as pd


def pcoa(Dm):
    n = Dm.shape[0]
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ (Dm ** 2) @ J
    w, v = np.linalg.eigh(B)
    order = np.argsort(w)[::-1]
    w, v = w[order], v[:, order]
    pos = np.clip(w, 0, None)
    X = v[:, :2] * np.sqrt(pos[:2])
    return X, w, pos


def stress(Dm, X):
    d = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=-1)
    iu = np.triu_indices(len(X), 1)
    return float(np.sqrt(((Dm[iu] - d[iu]) ** 2).sum() / (Dm[iu] ** 2).sum()))


def align(reference, target):
    """Rotate and reflect `target` onto `reference` without changing its scale."""
    A, B = reference - reference.mean(0), target - target.mean(0)
    U, _, Vt = np.linalg.svd(B.T @ A)
    return B @ (U @ Vt) + reference.mean(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--identity", required=True)
    ap.add_argument("--tm", required=True)
    ap.add_argument("--outdir", default=".")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    S = pd.read_csv(args.identity, index_col=0)
    T = pd.read_csv(args.tm, index_col=0).loc[S.index, S.columns]
    names = list(S.index)
    Dseq = (100 - S.values) / 100.0
    Dstr = 1.0 - T.values
    np.fill_diagonal(Dseq, 0); np.fill_diagonal(Dstr, 0)

    Xs, ws, ps = pcoa(Dseq)
    Xt, wt, pt = pcoa(Dstr)
    Xt_aligned = align(Xs, Xt)

    pd.DataFrame({"enzyme": names,
                  "sequence_PCo1": Xs[:, 0].round(4), "sequence_PCo2": Xs[:, 1].round(4),
                  "structure_PCo1": Xt_aligned[:, 0].round(4),
                  "structure_PCo2": Xt_aligned[:, 1].round(4)}
                 ).to_csv(os.path.join(args.outdir, "pcoa_coordinates.csv"), index=False)

    def quality(Dm, X, w, pos):
        d = np.linalg.norm(X[:, None] - X[None], axis=-1)
        return {"eigenvalues": [round(float(x), 6) for x in w],
                "percent_axis_1": round(100 * float(pos[0] / pos.sum()), 1),
                "percent_axis_2": round(100 * float(pos[1] / pos.sum()), 1),
                "kruskal_stress": round(stress(Dm, X), 4),
                "max_distance_error": round(float(np.abs(d - Dm).max()), 5),
                "negative_eigenvalue_present": bool((w < -1e-9).any())}

    json.dump({"enzymes": names,
               "sequence_space": quality(Dseq, Xs, ws, ps),
               "structural_space": quality(Dstr, Xt, wt, pt)},
              open(os.path.join(args.outdir, "pcoa_quality.json"), "w"), indent=2)


if __name__ == "__main__":
    main()
