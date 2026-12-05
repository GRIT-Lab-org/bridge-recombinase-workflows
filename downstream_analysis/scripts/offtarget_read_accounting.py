"""
Read accounting and reproducibility screen for the junction-capture off-target experiment.

The assay clusters sequencing reads by the genomic flank adjacent to the recombination junction.
Groups that match an annotated reference are labelled as on-target; everything else is reported
as a potential off-target group. This script summarises what the data can and cannot support.

Input
    --workbook  the analysis workbook containing a "Groups" sheet with the columns
                Sample, Group, Classification, Reads (n), Read support,
                Sample insertion denominator, Representative flank sequence.

Outputs (written to --outdir)
    read_accounting.csv   per sample: insertion reads, on-target reads per locus, donor-plasmid
                          reads, unannotated group and read counts, single-read group count,
                          largest group, and the on-target share of insertion reads
    recurrence.csv        per candidate flank (first 60 nt): number of samples in which it is
                          seen, total reads, number of groups

Interpretation note
    A candidate site is only credible if it recurs across replicates and can be placed on the
    genome. Where the analysis reference contains only the targeted chromosomes and the donor
    plasmid, any genuine off-target elsewhere in the genome is unannotated by construction, so
    the unannotated groups are not evidence of off-target activity. Report the recurrence count
    and the mapping reference alongside any site list.
"""
import argparse, os
import pandas as pd

ON_TARGET_SUFFIX = "on-target"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workbook", required=True)
    ap.add_argument("--outdir", default=".")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    g = pd.ExcelFile(args.workbook).parse("Groups")
    pot = g[g.Classification == "Potential off-target"].copy()
    on_groups = sorted({x for x in g.Group if isinstance(x, str) and x.endswith(ON_TARGET_SUFFIX)})

    rows = []
    for sample, sub in g.groupby("Sample"):
        denom = sub.loc[sub.Classification == "Potential off-target",
                        "Sample insertion denominator"]
        total = int(denom.iloc[0]) if len(denom) else 0
        rec = {"sample": sample, "insertion_reads": total}
        on_sum = 0
        for grp in on_groups:
            v = sub.loc[sub.Group == grp, "Reads (n)"]
            rec[grp.replace(" ", "_")] = int(v.iloc[0]) if len(v) else 0
            on_sum += rec[grp.replace(" ", "_")]
        p = sub[sub.Classification == "Potential off-target"]
        rec.update({
            "unannotated_groups": int(len(p)),
            "unannotated_reads": int(p["Reads (n)"].sum()),
            "single_read_groups": int((p["Read support"] == "Single read").sum()),
            "largest_group_reads": int(p["Reads (n)"].max()) if len(p) else 0,
            "on_target_share_percent": round(100 * on_sum / total, 3) if total else float("nan"),
        })
        rows.append(rec)
    acc = pd.DataFrame(rows)
    acc.to_csv(os.path.join(args.outdir, "read_accounting.csv"), index=False)

    pot["flank_key"] = pot["Representative flank sequence"].astype(str).str.upper().str[:60]
    rec = (pot.groupby("flank_key")
              .agg(samples=("Sample", "nunique"), reads=("Reads (n)", "sum"),
                   groups=("Group", "size"))
              .sort_values(["samples", "reads"], ascending=False))
    rec.to_csv(os.path.join(args.outdir, "recurrence.csv"))
    print(acc.to_string(index=False))
    print("\ncandidate groups:", len(pot),
          "| distinct flanks:", len(rec),
          "| recurring in more than one sample:", int((rec.samples > 1).sum()))


if __name__ == "__main__":
    main()
