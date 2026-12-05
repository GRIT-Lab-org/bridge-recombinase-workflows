"""Extract interface predicted aligned error from Boltz-2 output.

Two properties of the matrix govern how it is read and both are checked here.

  1. It is NOT symmetric. For this construct the two orientations differ by up to
     19.5 angstrom in the top-strand run, so every value reported is the mean of
     the two orientations. The script prints the measured asymmetry on each run.
  2. It is indexed by token, not by residue. Chain lengths and token
     boundaries are computed from the supplied job YAML.
     No study-specific token intervals are embedded in this public source.

Outputs a per-residue table with, for each of the 324 recombinase positions, the
minimum predicted aligned error to any bridge RNA token, aggregated over copies
both by minimum and by median. The aggregation matters: quartile boundaries of the
same distribution differ by several angstrom between the two, so any threshold must
be quoted together with the aggregation it was computed on.

Usage:
    python extract_pae.py --models results_flat --yaml job_top.yaml --out pae.csv
"""
import argparse, glob, os, re, csv
import numpy as np


def token_layout(yaml_text):
    """Return [(chain, kind, start, end)] with 1-based inclusive token indices."""
    protein = re.findall(r'sequence:\s*([ACDEFGHIKLMNPQRSTVWY]{200,})', yaml_text)[0]
    rna = re.findall(r'sequence:\s*([ACGU]{100,})', yaml_text)[0]
    dna = {c: re.search(r'id:\s*%s\s*\n\s*sequence:\s*(\S+)' % c, yaml_text).group(1)
           for c in 'TUVW'}
    layout, offset = [], 0
    for chain, seq, kind in ([(c, protein, 'protein') for c in 'ABCD']
                             + [('R', rna, 'bRNA')]
                             + [(c, dna[c], 'DNA') for c in 'TUVW']):
        layout.append((chain, kind, offset + 1, offset + len(seq)))
        offset += len(seq)
    return layout, offset


def load_matrix(path):
    data = np.load(path)
    key = 'pae' if 'pae' in data else data.files[0]
    return data[key]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--models', required=True)
    ap.add_argument('--yaml', required=True)
    ap.add_argument('--out', default='pae.csv')
    ap.add_argument('--protomer-length', type=int, default=324)
    args = ap.parse_args()

    yaml_text = open(args.yaml).read()
    layout, n_tokens = token_layout(yaml_text)
    rna = [(s, e) for _, kind, s, e in layout if kind == 'bRNA'][0]
    protomers = [(s, e) for _, kind, s, e in layout if kind == 'protein']

    rows = []
    asymmetry = 0.0
    for path in sorted(glob.glob(os.path.join(args.models, 'pae_draw*.npz'))):
        matrix = load_matrix(path)
        assert matrix.shape[0] == n_tokens, (
            'matrix is %d tokens, job specification implies %d' % (matrix.shape[0], n_tokens))
        asymmetry = max(asymmetry, float(np.abs(matrix - matrix.T).max()))
        sym = (matrix + matrix.T) / 2.0
        for start, end in protomers:
            rows.append(sym[start - 1:end, rna[0] - 1:rna[1]].min(axis=1))
    stack = np.stack(rows)

    with open(args.out, 'w', newline='') as fh:
        writer = csv.writer(fh)
        writer.writerow(['residue', 'copies', 'pae_to_bRNA_min_over_copies',
                         'pae_to_bRNA_median_over_copies'])
        for i in range(args.protomer_length):
            writer.writerow([i + 1, stack.shape[0], round(float(stack[:, i].min()), 2),
                             round(float(np.median(stack[:, i])), 2)])

    by_min = stack.min(axis=0)
    by_median = np.median(stack, axis=0)
    print('matrices: %d, copies: %d, token count verified: %d'
          % (len(glob.glob(os.path.join(args.models, 'pae_draw*.npz'))), stack.shape[0], n_tokens))
    print('maximum asymmetry between the two orientations: %.1f angstrom' % asymmetry)
    print('lower quartile of the per-residue distribution: %.2f angstrom when copies are '
          'aggregated by minimum, %.2f when aggregated by median'
          % (np.percentile(by_min, 25), np.percentile(by_median, 25)))


if __name__ == '__main__':
    main()
