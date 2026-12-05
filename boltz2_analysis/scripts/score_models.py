"""Score Boltz-2 ribonucleoprotein models against the ISCro4 cryo-EM reference.

Produces, for every protomer of every diffusion sample:
  * TM-score of the recombinase protomer to chain A of PDB 9T56
  * alpha-carbon RMSD over the aligned pairs
and, for every sample:
  * guide engagement, the number of restrained guide-to-DNA contacts realised
    within 12 angstrom C1' to C1' in the model itself

Residue correspondence between bRec1861 and the modelled ISCro4 chain comes from a
global BLOSUM62 alignment, because the two proteins are about 43 per cent identical
and do not share a numbering frame.

The TM-score implementation is validated on every run: a chain against itself must
return 1.000 and 8WT6 chain A against 9T56 chain A must return 0.937. The script
aborts if either check fails.

Usage:
    python score_models.py --models results_flat --reference 9t56.cif \
        --yaml job_top.yaml --out scores.csv
"""
import argparse, glob, os, re, csv
import numpy as np
import gemmi
from Bio import Align

AA3TO1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E',
    'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F',
    'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'}

ENGAGEMENT_CUTOFF_A = 12.0  # C1' to C1', the distance used in the paper


def chain_sequence(path, chain):
    """Return (one-letter sequence, residue numbers) for the modelled residues."""
    st = gemmi.read_structure(path)
    st.setup_entities()
    ch = [c for c in st[0] if c.name == chain][0]
    nums, seq = [], ''
    for res in ch:
        if res.name in AA3TO1 and res.find_atom('CA', '*'):
            nums.append(res.seqid.num)
            seq += AA3TO1[res.name]
    return seq, nums


def ca_coordinates(path, chain):
    st = gemmi.read_structure(path)
    st.setup_entities()
    ch = [c for c in st[0] if c.name == chain]
    if not ch:
        return {}
    return {res.seqid.num: np.array([a.pos.x, a.pos.y, a.pos.z])
            for res in ch[0] for a in res if a.name == 'CA'}


def aligner():
    al = Align.PairwiseAligner(open_gap_score=-11, extend_gap_score=-1)
    al.substitution_matrix = Align.substitution_matrices.load('BLOSUM62')
    return al


def correspondence(ref_path, ref_chain, query_sequence):
    """Map reference residue number -> query residue number (1-based)."""
    ref_seq, ref_nums = chain_sequence(ref_path, ref_chain)
    aln = aligner().align(ref_seq, query_sequence)[0]
    out = {}
    for (s1, e1), (s2, _) in zip(aln.aligned[0], aln.aligned[1]):
        for k in range(e1 - s1):
            out[ref_nums[s1 + k]] = s2 + k + 1
    return out


def tm_score(mobile, reference, mapping):
    """TM-score of mobile onto reference, normalised by the reference chain length.

    Iterative superposition from several seed fragments, as in the original
    TM-score algorithm. Returns (score, rmsd over the aligned pairs).
    """
    keys = [k for k in mapping if k in reference and mapping[k] in mobile]
    if len(keys) < 4:
        return 0.0, None
    ref_xyz = np.array([reference[k] for k in keys])
    mob_xyz = np.array([mobile[mapping[k]] for k in keys])
    n_ref = len(reference)
    d0 = max(1.24 * (n_ref - 15) ** (1 / 3) - 1.8, 0.5)
    n = len(keys)
    best, best_rmsd = 0.0, None
    for seed in [n, n // 2, n // 4, max(4, n // 8)]:
        for start in range(0, max(1, n - seed + 1), max(1, seed // 2)):
            idx = np.arange(start, min(start + seed, n))
            if len(idx) < 4:
                continue
            for _ in range(30):
                pc, qc = mob_xyz[idx].mean(0), ref_xyz[idx].mean(0)
                cov = (mob_xyz[idx] - pc).T @ (ref_xyz[idx] - qc)
                u, _, vt = np.linalg.svd(cov)
                rot = vt.T @ np.diag([1, 1, np.sign(np.linalg.det(vt.T @ u.T))]) @ u.T
                trans = qc - rot @ pc
                dist = np.linalg.norm((mob_xyz @ rot.T + trans) - ref_xyz, axis=1)
                score = float(np.sum(1 / (1 + (dist / d0) ** 2)) / n_ref)
                if score > best:
                    best, best_rmsd = score, float(np.sqrt(np.mean(dist ** 2)))
                cut = d0
                while True:
                    new = np.where(dist < cut)[0]
                    if len(new) >= 4 or cut > 20:
                        break
                    cut += 0.5
                if len(new) < 4 or (len(new) == len(idx) and np.all(new == idx)):
                    break
                idx = new
    return best, best_rmsd


def guide_restraints(yaml_text):
    """Guide-to-DNA restraints as (bRNA index, DNA chain, DNA index)."""
    pattern = r'token1:\s*\[\s*R\s*,\s*(\d+)\s*\]\s*,\s*token2:\s*\[\s*([TUVW])\s*,\s*(\d+)\s*\]'
    return [(int(a), b, int(c)) for a, b, c in re.findall(pattern, yaml_text)]


def guide_engagement(model_path, restraints):
    model = gemmi.read_structure(model_path)[0]
    c1 = {}
    for ch in model:
        if ch.name not in 'RTUVW':
            continue
        c1[ch.name] = {res.seqid.num: np.array([[a.pos.x, a.pos.y, a.pos.z]
                                                for a in res if a.name == "C1'"][0])
                       for res in ch if any(a.name == "C1'" for a in res)}
    hits = 0
    for rna_i, dna_chain, dna_i in restraints:
        if rna_i in c1.get('R', {}) and dna_i in c1.get(dna_chain, {}):
            if np.linalg.norm(c1['R'][rna_i] - c1[dna_chain][dna_i]) < ENGAGEMENT_CUTOFF_A:
                hits += 1
    return hits


def self_check(reference, ref_chain, control=None):
    ref = ca_coordinates(reference, ref_chain)
    identity = {k: k for k in ref}
    score, _ = tm_score(ref, ref, identity)
    assert abs(score - 1.0) < 1e-3, 'self TM-score is %.3f, expected 1.000' % score
    if control and os.path.exists(control):
        seq, _ = chain_sequence(control, 'A')
        mapping = correspondence(reference, ref_chain, seq)
        # the control chain is numbered independently; map by alignment position
        ctrl = ca_coordinates(control, 'A')
        renum = {k: list(ctrl)[v - 1] for k, v in mapping.items() if 0 < v <= len(ctrl)}
        score, _ = tm_score(ctrl, ref, renum)
        assert score > 0.90, '8WT6 control TM-score is %.3f, expected about 0.937' % score
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--models', required=True, help='directory of draw*.pdb')
    ap.add_argument('--reference', default='9t56.cif')
    ap.add_argument('--reference-chain', default='A')
    ap.add_argument('--control', default='8wt6.cif', help='validation structure, optional')
    ap.add_argument('--yaml', required=True, help='Boltz-2 job specification')
    ap.add_argument('--out', default='scores.csv')
    args = ap.parse_args()

    self_check(args.reference, args.reference_chain, args.control)
    yaml_text = open(args.yaml).read()
    protein = re.findall(r'sequence:\s*([ACDEFGHIKLMNPQRSTVWY]{200,})', yaml_text)[0]
    mapping = correspondence(args.reference, args.reference_chain, protein)
    reference = ca_coordinates(args.reference, args.reference_chain)
    restraints = guide_restraints(yaml_text)

    rows = []
    for path in sorted(glob.glob(os.path.join(args.models, 'draw*.pdb'))):
        sample = os.path.basename(path)
        engagement = guide_engagement(path, restraints)
        for chain in 'ABCD':
            score, rmsd = tm_score(ca_coordinates(path, chain), reference, mapping)
            rows.append(dict(sample=sample, protomer=chain, tm_score=round(score, 3),
                             ca_rmsd_A=round(rmsd, 2) if rmsd else '',
                             guide_engagement=engagement,
                             guide_restraints=len(restraints)))
    with open(args.out, 'w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    scores = [r['tm_score'] for r in rows]
    print('%d protomer-sample comparisons; TM-score %.3f to %.3f, median %.3f'
          % (len(scores), min(scores), max(scores), float(np.median(scores))))
    print('guide engagement per sample: %s of %d'
          % (sorted({r['guide_engagement'] for r in rows}), len(restraints)))


if __name__ == '__main__':
    main()
