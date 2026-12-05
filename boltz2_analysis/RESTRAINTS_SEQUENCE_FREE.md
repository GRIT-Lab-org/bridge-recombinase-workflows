# Boltz-2 restraint methodology

| Category | Number | Ceiling | Forced | Provenance |
|---|---:|---:|---|---|
| Clade-specific bRNA secondary-structure contacts | 44 | 11 Å | Yes | Clade consensus checked against ViennaRNA MFE |
| Cryo-EM-register guide-DNA pairing | 36 | 11 Å | Yes | ISCro4 9T56 register: 29 guide pairs + 7 fringe pairs; LTG 9, RTG 8, LDG 10, RDG 9 |
| Inter-protomer tetramer assembly | 19 | 11 Å | Yes | Assembly scaffold, no verified ISCro4-side pair mapping |
| Protein-DNA catalytic positioning | 10 | 10 Å | Yes | ISCro4 Asp11, Glu60, Ser241 (PDB 9T56) |

The 19 inter-protomer restraints span A-B (5), A-D (5), B-C (5) and C-D (4), and exclude the catalytic positions. The 44 bRNA contacts were **not** transferred from ISCro4; they were defined in the construct's own clade-consensus numbering. PDB 9T56 contains separate RNA chains E and F and cannot be used as a continuous 44-pair template. The guide-DNA **pairing register** was reference-derived from 9T56 cryo-EM (29 guide pairs and 7 fringe pairs); the R-loop input sequences were designed separately. 

ISCro4 protein-guide contacts at Ser13, Ala15, Ser63, Ser140, Asn246 and Arg247 were intentionally not imposed. The catalytic positions are reference-side residues supported by mutagenesis, not a general reference-contact transfer. See `REFERENCE_RESTRAINT_METHODS.md` for background. 
