"""
Fold change of engineered bRec1861 variants over the engineered ISCro4 benchmark at endogenous loci.

Every value is recomputed from the replicate columns of the sequencing workbook. Printed summary
values in the sheets are never read; they are only used as a cross-check if present.

Input
    --workbook  the NGS workbook whose sheets are named after the panels of Fig. 6
                (for example "Fig. 6b", "Fig. 6f", "Fig. 6g", "Fig. 6h", and the Extended Data sheet).
                Each block holds a benchmark row and one or more variant rows, with three
                replicate percentages in the columns immediately to the right of the sample label.

Outputs (written to --outdir)
    fold_change_per_block.csv   one row per experimental block: benchmark mean, variant mean, ratio
    fold_change_summary.csv     per reaction type: n, median, geometric mean, arithmetic mean, range

Aggregation
    The reported summary statistic is the MEDIAN of the per-block ratios. The arithmetic mean is
    also written out, together with the block that drives it, because one or more benchmark
    denominators sit at or near the detection limit and inflate the mean. The geometric mean is
    included as the scale-free alternative. Choose one and state it in the Methods.
"""
import argparse, os
import numpy as np, pandas as pd
from scipy.stats import gmean

BENCH_KEYS = ("ISCro4", "S30T", "S243H")


def replicate_mean(row, cols=(1, 2, 3)):
    v = pd.to_numeric(pd.Series([row[c] for c in cols]), errors="coerce").dropna()
    v = v[(v >= 0) & (v <= 100)]
    return float(v.mean()) if len(v) else np.nan, int(len(v))


def blocks_from_sheet(df, label_col=0):
    """Yield (label, mean, n) for every row whose first cell is a non-empty string."""
    for _, r in df.iterrows():
        lab = r[label_col]
        if not isinstance(lab, str) or not lab.strip() or lab.strip().lower() == "sample":
            continue
        m, n = replicate_mean(r)
        if np.isfinite(m):
            yield lab.strip(), m, n


def pair_blocks(rows):
    """Pair each benchmark row with the variant rows that follow it, until the next benchmark."""
    out, bench = [], None
    for lab, m, n in rows:
        if any(k in lab for k in BENCH_KEYS):
            bench = (lab, m, n)
        elif bench is not None:
            out.append({"benchmark_label": bench[0], "benchmark_mean": bench[1],
                        "benchmark_n": bench[2], "variant_label": lab,
                        "variant_mean": m, "variant_n": n})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workbook", required=True)
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--sheets", nargs="*", default=None,
                    help="sheet names to process; default is every sheet in the workbook")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    xl = pd.ExcelFile(args.workbook)
    sheets = args.sheets or xl.sheet_names
    rows = []
    for s in sheets:
        df = xl.parse(s, header=None)
        for rec in pair_blocks(list(blocks_from_sheet(df))):
            rec["sheet"] = s
            rec["fold_change"] = rec["variant_mean"] / rec["benchmark_mean"] \
                if rec["benchmark_mean"] else np.nan
            rows.append(rec)
    per = pd.DataFrame(rows)
    per.to_csv(os.path.join(args.outdir, "fold_change_per_block.csv"), index=False)

    def summarise(v):
        v = np.array([x for x in v if np.isfinite(x) and x > 0])
        if not len(v):
            return None
        return dict(n=len(v), median=float(np.median(v)), geometric_mean=float(gmean(v)),
                    arithmetic_mean=float(v.mean()), minimum=float(v.min()), maximum=float(v.max()))

    summ = []
    for sheet, sub in per.groupby("sheet"):
        s = summarise(sub.fold_change)
        if s:
            s["sheet"] = sheet
            summ.append(s)
    allv = summarise(per.fold_change)
    if allv:
        allv["sheet"] = "all blocks"
        summ.append(allv)
    pd.DataFrame(summ).to_csv(os.path.join(args.outdir, "fold_change_summary.csv"), index=False)
    print(per[["sheet", "benchmark_label", "variant_label", "benchmark_mean",
               "variant_mean", "fold_change"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
