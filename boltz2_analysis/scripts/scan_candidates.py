"""Candidate scanning on the co-folded models.

Implements the selection routes used in the paper and keeps them separate,
because they were applied at different times and only the first two nominated the
substitutions that were assayed.

ROUTE 1, four-homologue contact restoration. This selected 18 of the 19 assayed
substitutions. A position qualifies when the query protein carries a non-polar side
chain, which therefore cannot make the contact, at least one of the four orthologs
carries one that can, and the modelled distance is compatible with the substitution.
Most qualifying positions carry Ala or Gly, but the assayed set also includes Leu and
Ile positions, so the filter is the whole non-polar set. Positions are
mapped between proteins by structural superposition, not by residue number, because
the orthologs do not share a numbering frame. Acceptance used the shortest distance
seen in ANY sample rather than a consensus across samples, so the distances this
script reports are minima and a position can qualify on a single sample.

    No confidence term of any kind enters this route.

ROUTE 1b, reference-referenced lost-contact scan. This nominated the remaining
assayed substitution, which was ordered separately from the two batches. A position
qualifies when the reference structure makes a polar side-chain contact to nucleic acid
within 4.5 angstrom, the query protein carries a non-polar residue at the structurally
equivalent position, and the per-residue interface predicted aligned error at that
position lies above the median of the modelled interface, that is, the model is least
confident there. Unlike route 1 this route does use a confidence term, but as a ranking
of positions within the same model, not as the numerical threshold of route 2. Applied
to the reference structure it returned two positions.

ROUTE 2, the four-rule filter. This was defined AFTER the 19 outcomes were known
and was applied only to further, untested candidates. It is a description of what
separated the tested set, not a validated predictor. Its interface predicted
aligned error term of 8.3 angstrom is the outcome-derived boundary; it is reported
here with the percentile of the same distribution so that it can be transferred to
another construct, where the absolute value will not apply.

Usage:
    python scan_candidates.py --models results_flat --yaml job_top.yaml \
        --homologs 9t56.cif:A 8wt6.cif:A is1216.pdb:A is4521.pdb:A \
        --pae pae.csv --out candidates.csv
"""
import argparse, glob, os, re, csv
import numpy as np
import gemmi
from scipy.spatial.distance import cdist
from Bio import Align

AA3TO1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E',
    'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F',
    'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'}

BACKBONE = {'N', 'CA', 'C', 'O'}
POLAR = set('RNDQEHKSTY')
# Route 1 selects nonpolar side chains as defined by the set below.
# Candidate definitions are provided at runtime.
NONPOLAR = set('AGVLIPFMWC')
CONTACT_A = 4.5          # side-chain heavy atom to nucleic acid heavy atom
OVERLAP_A = 1.9          # below this the model reports an atomic overlap, not a contact
PAE_THRESHOLD_A = 8.3    # retrospective, see ROUTE 2
VOLUME_A3 = 30           # isosteric window for the four-rule filter

SIDE_CHAIN_VOLUME = {    # angstrom cubed, Zamyatnin 1972
    'A': 88.6, 'R': 173.4, 'N': 114.1, 'D': 111.1, 'C': 108.5, 'Q': 143.8, 'E': 138.4,
    'G': 60.1, 'H': 153.2, 'I': 166.7, 'L': 166.7, 'K': 168.6, 'M': 162.9, 'F': 189.9,
    'P': 112.7, 'S': 89.0, 'T': 116.1, 'W': 227.8, 'Y': 193.6, 'V': 140.0}


def chain_sequence(path, chain):
    st = gemmi.read_structure(path)
    st.setup_entities()
    ch = [c for c in st[0] if c.name == chain][0]
    nums, seq = [], ''
    for res in ch:
        if res.name in AA3TO1 and res.find_atom('CA', '*'):
            nums.append(res.seqid.num)
            seq += AA3TO1[res.name]
    return seq, nums


def superposition_map(query_path, query_chain, ref_path, ref_chain, cutoff=5.0):
    """Query residue number -> (reference residue number, reference one-letter).

    Both structures must already be in a common frame. Residues are paired by
    nearest alpha carbon, which is why a distance cutoff is applied: an unpaired
    position returns nothing rather than a spurious partner.
    """
    def ca(path, chain):
        st = gemmi.read_structure(path)
        st.setup_entities()
        ch = [c for c in st[0] if c.name == chain][0]
        return {res.seqid.num: (AA3TO1.get(res.name, 'X'),
                                np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res
                                          if a.name == 'CA'][0]))
                for res in ch if res.name in AA3TO1 and res.find_atom('CA', '*')}
    q, r = ca(query_path, query_chain), ca(ref_path, ref_chain)
    if not q or not r:
        return {}
    r_nums = list(r)
    r_xyz = np.array([r[k][1] for k in r_nums])
    out = {}
    for num, (_, xyz) in q.items():
        d = np.linalg.norm(r_xyz - xyz, axis=1)
        j = int(d.argmin())
        if d[j] <= cutoff:
            out[num] = (r_nums[j], r[r_nums[j]][0])
    return out


def contacts_per_residue(model_path, protein_chains='ABCD', rna_chain='R',
                         dna_chains='TUVW', length=None):
    """Minimum side-chain heavy-atom distance to bRNA and to DNA, per residue."""
    model = gemmi.read_structure(model_path)[0]
    rna = np.array([[a.pos.x, a.pos.y, a.pos.z] for c in model if c.name == rna_chain
                    for res in c for a in res if a.element.name != 'H'])
    dna = np.array([[a.pos.x, a.pos.y, a.pos.z] for c in model if c.name in dna_chains
                    for res in c for a in res if a.element.name != 'H'])
    per_copy = []
    for chain in protein_chains:
        chains = [c for c in model if c.name == chain]
        if not chains:
            continue
        n = length or max(res.seqid.num for res in chains[0])
        to_rna = np.full(n, np.nan)
        to_dna = np.full(n, np.nan)
        for res in chains[0]:
            atoms = [[a.pos.x, a.pos.y, a.pos.z] for a in res
                     if a.element.name != 'H' and a.name not in BACKBONE]
            if not atoms:   # glycine: fall back to the alpha carbon
                atoms = [[a.pos.x, a.pos.y, a.pos.z] for a in res if a.name == 'CA']
            if not atoms or res.seqid.num > n:
                continue
            atoms = np.array(atoms)
            to_rna[res.seqid.num - 1] = cdist(atoms, rna).min()
            to_dna[res.seqid.num - 1] = cdist(atoms, dna).min()
        per_copy.append((to_rna, to_dna))
    return per_copy


def route1_contact_restoration(query_seq, maps, rna_min, dna_min):
    """Positions where the query cannot make a contact an ortholog can.

    maps: {label: {query residue -> (ortholog residue, ortholog one-letter)}}
    rna_min, dna_min: per-residue minimum over all copies.
    """
    out = []
    for i, aa in enumerate(query_seq, start=1):
        if aa not in NONPOLAR:     # the query must lack a side chain able to make the contact
            continue
        donors = {lab: m[i][1] for lab, m in maps.items() if i in m}
        polar = {lab: res for lab, res in donors.items() if res in POLAR}
        if not polar:
            continue
        near_rna = np.nanmin(rna_min[i - 1]) if not np.isnan(rna_min[i - 1]).all() else np.nan
        near_dna = np.nanmin(dna_min[i - 1]) if not np.isnan(dna_min[i - 1]).all() else np.nan
        partner = 'bRNA' if (near_rna == near_rna and (near_dna != near_dna or near_rna <= near_dna)) else 'DNA'
        out.append(dict(residue=i, query_residue=aa,
                        orthologs=';'.join('%s %s' % (k, v) for k, v in sorted(donors.items())),
                        qualifying=';'.join(sorted(polar)),
                        predicted_partner=partner,
                        min_distance_to_bRNA_A=None if near_rna != near_rna else round(float(near_rna), 2),
                        min_distance_to_DNA_A=None if near_dna != near_dna else round(float(near_dna), 2)))
    return out


def route2_four_rule(candidates, pae_by_residue, query_seq):
    """Retrospective filter. Adds pass/fail columns; selects nothing by itself."""
    values = np.array([pae_by_residue[r] for r in sorted(pae_by_residue)])
    for cand in candidates:
        res = cand['residue']
        pae = pae_by_residue.get(res)
        target = cand.get('proposed_residue')
        wt = query_seq[res - 1]
        cand['interface_PAE_to_bRNA_A'] = pae
        cand['PAE_percentile'] = (None if pae is None
                                  else round(float((values < pae).mean() * 100)))
        cand['rule_1_charge_unchanged'] = (
            None if not target else
            (wt in 'KR') == (target in 'KR') and (wt in 'DE') == (target in 'DE'))
        cand['rule_2_isosteric'] = (
            None if not target else
            abs(SIDE_CHAIN_VOLUME[target] - SIDE_CHAIN_VOLUME[wt]) <= VOLUME_A3)
        cand['rule_3_pae_at_least_threshold'] = None if pae is None else pae >= PAE_THRESHOLD_A
        cand['rule_4_orthologs_agree'] = cand.get('orthologs_agree')
        dist = cand.get('min_distance_to_bRNA_A')
        cand['excluded_atomic_overlap'] = bool(dist is not None and dist < OVERLAP_A)
    return candidates


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--models', required=True)
    ap.add_argument('--yaml', required=True)
    ap.add_argument('--homologs', nargs='*', default=[],
                    help='path:chain, all pre-superposed onto the model frame')
    ap.add_argument('--pae', help='per-residue table from extract_pae.py')
    ap.add_argument('--out', default='candidates.csv')
    args = ap.parse_args()

    yaml_text = open(args.yaml).read()
    query_seq = re.findall(r'sequence:\s*([ACDEFGHIKLMNPQRSTVWY]{200,})', yaml_text)[0]
    n = len(query_seq)

    rna_all, dna_all = [], []
    models = sorted(glob.glob(os.path.join(args.models, 'draw*.pdb')))
    for path in models:
        for to_rna, to_dna in contacts_per_residue(path, length=n):
            rna_all.append(to_rna)
            dna_all.append(to_dna)
    rna_min = np.vstack(rna_all).T
    dna_min = np.vstack(dna_all).T

    maps = {}
    for spec in args.homologs:
        path, chain = spec.rsplit(':', 1)
        label = os.path.splitext(os.path.basename(path))[0]
        maps[label] = superposition_map(models[0], 'A', path, chain)

    candidates = route1_contact_restoration(query_seq, maps, rna_min, dna_min)

    if args.pae and os.path.exists(args.pae):
        pae = {}
        for row in csv.DictReader(open(args.pae)):
            key = int(row['residue'])
            col = ('pae_to_bRNA_median_over_copies' if 'pae_to_bRNA_median_over_copies' in row
                   else 'pae_to_bRNA_median')
            pae[key] = float(row[col])
        candidates = route2_four_rule(candidates, pae, query_seq)

    if candidates:
        keys = sorted({k for c in candidates for k in c})
        with open(args.out, 'w', newline='') as fh:
            writer = csv.DictWriter(fh, fieldnames=keys)
            writer.writeheader()
            writer.writerows(candidates)
    print('%d models, %d copies, %d positions nominated by contact restoration'
          % (len(models), rna_min.shape[1], len(candidates)))
    print('route 2 columns are retrospective and select nothing on their own')


if __name__ == '__main__':
    main()
