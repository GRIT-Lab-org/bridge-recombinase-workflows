# Reference and restraint design provenance

The top-strand Boltz-2 modelling used **109 forced contact restraints**: 44 bRNA secondary-structure restraints (11 Å), 36 guide-to-DNA restraints (11 Å), 19 tetramer-interface protein-protein restraints (11 Å), and 10 catalytic protein-DNA restraints (10 Å).

| Group | Count | Methodological basis | Reference interpretation |
|---|---:|---|---|
| bRNA secondary structure | 44 | Clade consensus, checked against ViennaRNA minimum-free-energy folds | None recorded; not transferred from 9T56 |
| Guide-to-DNA | 36 | **ISCro4 9T56 cryo-EM pairing register**: 29 guide base pairs plus 7 extended-arm fringe pairs | Reference-derived register, but no verified 36-pair reference-numbered table |
| Tetramer protein-protein | 19 | Assembly scaffold (A-B 5, A-D 5, B-C 5, C-D 4) | None recorded; excludes catalytic sites |
| Catalytic protein-DNA | 10 | ISCro4 Asp11, Glu60, Ser241, chosen from mutagenesis | Reference-side catalytic residues known; nearest scissile DNA, not general contact transfer |

The guide pairing *register* was based on the 9T56 cryo-EM structure (29 register pairs and 7 fringe pairs). The R-loop *input sequences* were separately designed to enforce complementarity. 

The 44 clade-specific bRNA contacts were not copied from ISCro4. PDB 9T56 contains separate target-binding and donor-binding RNA chains E and F; 25 observed intramolecular base pairs in those chains are reference observations, not the source of the 44 constraints. The 19 interface restraints were scaffold constraints, not verified ISCro4 residue transfers.

The catalytic group uses ISCro4 PDB 9T56 residue numbering (Asp11, Glu60 and Ser241) and targets scissile DNA. Distances in the reference analysis exclude Mg ions: ten measured catalytic instances range from 2.47 to 4.95 Å, with Ser241 absent from modelled coordinates in protomers B and D. These measurements describe the reference structure, not the modelling restraints.

ISCro4 protein-to-guide contacts at Ser13, Ala15, Ser63, Ser140, Asn246 and Arg247 were not imposed as restraints.
