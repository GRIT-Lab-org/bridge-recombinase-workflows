"""
Junction read-length feasibility check for a paired-end sequencing run.

Given the per-read table of an existing run, reports whether a chosen read length can
(i) merge the two mates and (ii) place the junction far enough from the read start to leave
usable flanking sequence for mapping.

Input
    --workbook  the analysis workbook
    --sheet     the per-read sheet, which must contain "Read length (bp)" and
                "Junction start (1-based)"
    --read-length  single-end read length to evaluate, default 150

Output
    printed summary and read_length_feasibility.csv

Why both checks matter
    Merging requires the two mates to overlap, so the amplicon must be no longer than twice the
    read length minus the required overlap. Mapping requires the junction plus a flank of at
    least the chosen minimum to fall inside one read. A read that reaches the junction but
    carries no flank beyond it cannot be placed on the genome.
"""
import argparse, os
import numpy as np, pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workbook", required=True)
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--read-length", type=int, default=150)
    ap.add_argument("--flank", type=int, nargs="*", default=[30, 50])
    ap.add_argument("--outdir", default=".")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    df = pd.ExcelFile(args.workbook).parse(args.sheet)
    rl = pd.to_numeric(df["Read length (bp)"], errors="coerce")
    jn = pd.to_numeric(df["Junction start (1-based)"], errors="coerce")
    keep = rl.notna() & jn.notna()
    rl, jn = rl[keep], jn[keep]

    L = args.read_length
    out = {
        "reads": int(len(rl)),
        "amplicon_mean": round(float(rl.mean()), 1),
        "amplicon_sd": round(float(rl.std()), 1),
        "amplicon_median": round(float(rl.median()), 1),
        "junction_start_median": round(float(jn.median()), 1),
        "junction_start_min": round(float(jn.min()), 1),
        f"mergeable_at_2x{L}_percent": round(100 * float((rl <= 2 * L - 5).mean()), 1),
        f"gap_in_middle_at_2x{L}_percent": round(100 * float((rl > 2 * L).mean()), 1),
    }
    for f in args.flank:
        out[f"junction_plus_{f}bp_inside_{L}bp_percent"] = round(
            100 * float(((jn + f) <= L).mean()), 1)
    pd.DataFrame([out]).to_csv(os.path.join(args.outdir, "read_length_feasibility.csv"), index=False)
    for k, v in out.items():
        print(f"{k:44s} {v}")


if __name__ == "__main__":
    main()
