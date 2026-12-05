# Bridge recombinase structural clustering

This module clusters AlphaFold3-predicted bridge recombinase structures using
pairwise TM-align scores and UPGMA, then exports the result as a Newick tree.
It is the structural-clustering analysis module of the manuscript repository;
it does not assign the RNA clades documented in `../RNA_clade/`.

Contributors: Zi Jia Goh and Siyou He.

## Workflow summary

```text
selected AlphaFold3 CIFs
  -> mean atom pLDDT filtering
  -> all unique pairwise TM-align comparisons
  -> min-max score normalization
  -> UPGMA clustering
  -> Newick tree
```

## Supply your structures

Put your downloaded AlphaFold3 **`.cif` files in `data/`**, with one selected
model per protein (for example, the top-ranked model or your selected model 0).
Use single-protein structures, not protein complexes. Confidence JSON files are
not required.

## Install and run

Use Python 3.12. Install [TM-align](https://zhanggroup.org/TM-align/) separately
and make its `TMalign` executable available on your `PATH`.
Run these commands from the `clustering/` directory:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python pipeline.py --jobs 4
```

The pipeline reads `data/`, filters structures with **mean atom pLDDT ≥70**,
calculates each unique pair once, mirrors the score matrix, applies min-max
normalization, writes `results/03_normalized/fulltm_norm.csv`, clusters with
UPGMA, and exports `results/05_tree/tree.newick`.
All scripts use the same repository-relative defaults; no source edits are needed.

Use `--input /other/cif/folder` or `--output /new/results/folder` to change paths.


## Run individual stages

```bash
python scripts/01_filter_plddt.py
python scripts/02_pairwise_tmalign.py --jobs 4
python scripts/03_normalize_tm.py
python scripts/04_upgma.py
python scripts/05_export_newick.py
```

These run the same functions as `pipeline.py`, in the same order. Run either
the full pipeline or the individual stages in a fresh output location.
For a raw-score check only, use `python pipeline.py --raw-only --jobs 4`.

## Results

- `results/01_filtered/`: retained CIFs and a pLDDT inclusion/exclusion table.
- `results/02_pairwise/`: raw TM-score matrix, individual scores and input checksums.
- `results/03_normalized/fulltm_norm.csv`: globally normalized matrix consumed
  by both the full-protein tree stage and the downstream RNA-clade workflow.
- `results/04_upgma/`: distances, linkage table and leaf labels.
- `results/05_tree/tree.newick`: final tree.

Each stage records its parameters, software versions, input checksums, and
completion status in `run.json`.
