# Bridge recombinase analysis workflows

Computational workflows accompanying the study of divergent bridge recombinases and genome editing.

Repository: https://github.com/GRIT-Lab-org/bridge-recombinase-workflows

## Contents

- `structure_clustering/`: protein structure quality filtering, TM-align similarity calculation, UPGMA clustering and Newick export.
- `downstream_analysis/`: clade-level sequence/structure comparisons, Mantel and partial Mantel analyses, five-system comparisons, PCoA and related analysis utilities.
- `boltz2_analysis/`: scripts for model scoring, PAE extraction and candidate scanning, plus cryo-EM-register restraint provenance and reference-based catalytic positioning methodology.

## Input data

The workflows accept user-provided input files. See each module for input formats and usage.

## Boltz-2 modelling

See `boltz2_analysis/REFERENCE_RESTRAINT_METHODS.md`, `boltz2_analysis/RESTRAINTS_SEQUENCE_FREE.md`, `boltz2_analysis/TOKEN_INDEX_AND_METRICS.md` for the four restraint categories, distance ceilings, restraint design methodology, and verified ISCro4 catalytic-reference residues. Boltz-2 v2.2.1 used five independent runs per substrate state, one diffusion sample per run, 300 sampling steps and five recycling iterations. No fixed random seed was used for these Boltz-2 runs. The analysis scripts accept user-provided structural predictions.

## Environment and usage

Each subfolder contains scripts and, where available, dependency specifications. See individual script command-line help and existing source comments for usage. Required external programs may include AlphaFold3, TM-align, LocARNA 2.0.1, ViennaRNA 2.7.2 and Boltz-2 2.2.1, depending on the analysis. 

## Citation

Please cite the accompanying research article when using these workflows.

## Boltz-2 notebooks

Two Colab notebooks in `boltz2_analysis/notebooks/` provide examples of model execution and output processing. Supply a Boltz-2 input YAML as described in each notebook.

## Restraint provenance

Guide-to-DNA restraints follow the cryo-EM pairing register: 29 register pairs plus 7 cryo-EM fringe pairs. The 44 bRNA secondary-structure and 19 tetramer restraints have no verified ISCro4-side pair table. See `boltz2_analysis/REFERENCE_RESTRAINT_METHODS.md`. 


