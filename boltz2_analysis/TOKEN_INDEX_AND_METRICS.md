# Token-index mapping and derived structural metrics

## Token mapping
A Boltz-2 complex may contain protein chains A-D, bridge RNA R, target DNA T/U and donor DNA V/W. Token indices are model-output indices, not PDB residue numbers. A token map must be generated from the input YAML and actual output token order. Do not assume that a 1-based residue index equals a 0-based token index. Check chain boundaries, chain lengths, and total token count before indexing any PAE array. 

## PAE extraction
`boltz2_analysis/scripts/extract_pae.py` reads model output and job YAML. Predicted aligned error is directional. For each token pair (i,j), calculate symmetric PAE as `(PAE[i,j] + PAE[j,i])/2` before reporting per-residue protein-to-bRNA errors. Record the maximum asymmetry as a diagnostic. For each protein position aggregate across four protomers and five independent samples using separately reported minimum and median; do not mix the two statistics.

## Contact distances
`score_models.py` and `scan_candidates.py` use supplied structural coordinates to evaluate protein-bRNA, protein-DNA and reference-aligned geometry. Side-chain distances should be labelled by atom selection and aggregation method. Unminimized Boltz output may contain steric clashes, so extremely short distances are not automatically favorable contacts. The ISCro4 reference structure is PDB 9T56.

## Input and output validation
For a Boltz-2 job, parse the actual chain order and lengths, construct contiguous 1-based token intervals, and verify the sum against each square PAE matrix dimension before accessing any token. For zero-based numpy indexing subtract one from both inclusive endpoints. Reject missing chains, ambiguous sequence declarations, or non-square matrices. Do not treat any example length as a fixed constant.

## Synthetic checks
The public tests in `boltz2_analysis/tests/test_public_methods.py` check directional PAE averaging, synthetic token layout, and matrix selection using synthetic data.

## Dynamic residue mapping
`score_models.py` and `scan_candidates.py` derive residue mappings from supplied sequence alignments and structures.
