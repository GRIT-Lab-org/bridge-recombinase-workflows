# Contributors: Zi Jia Goh and Siyou He
"""Final fitted clustering reconstruction. Reference sets are used only post hoc."""
from pathlib import Path
import argparse, csv, hashlib, json, re, sys
from collections import Counter
import numpy as np
import scipy
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform
import openpyxl
from recovered_clade_core import Balancer

REPO = Path(__file__).resolve().parent.parent

def write_csv(path, rows):
    with path.open('w', newline='', encoding='utf8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)

def letters(n):
    result = ''
    while n:
        n, r = divmod(n-1, 26); result = chr(65+r)+result
    return result

def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''): h.update(block)
    return h.hexdigest()

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--data-dir', type=Path, default=REPO/'input',
                   help='Default directory for fulltm_norm.csv and the workbook')
    p.add_argument('--matrix', type=Path,
                   help='Globally normalized full-collection TM matrix (default: DATA_DIR/fulltm_norm.csv)')
    p.add_argument('--workbook', type=Path,
                   help='Sequence metadata workbook (default: DATA_DIR/2nd_result_full_recombinase_analysis.xlsx)')
    naming = p.add_mutually_exclusive_group()
    naming.add_argument('--reference', type=Path,
                        help='Optional external historical membership table for validation and letter names')
    naming.add_argument('--no-reference', action='store_true',
                        help='Export numeric groups only (the default); retained for compatibility')
    p.add_argument('--output', type=Path, default=REPO/'work/clustering')
    args = p.parse_args()
    data_dir = args.data_dir.resolve()
    matrix_path = (args.matrix or data_dir/'fulltm_norm.csv').resolve()
    workbook_path = (args.workbook or data_dir/'2nd_result_full_recombinase_analysis.xlsx').resolve()
    out = args.output.resolve(); out.mkdir(parents=True, exist_ok=True)
    wb = openpyxl.load_workbook(workbook_path, read_only=True, data_only=True)
    records = list(wb['SUMMARY'].values)[1:]; wb.close()
    eligible = {str(r[0]) for r in records if len(r[6] or '') >= 220 and len(r[7] or '') >= 135}
    exclusions = [dict(recid=str(r[0]), left_flank_nt=len(r[6] or ''), right_flank_nt=len(r[7] or ''), reason='raw flank below left 220 or right 135 nt') for r in records if str(r[0]) not in eligible]
    with matrix_path.open(newline='') as f:
        reader = csv.reader(f); labels = next(reader)[1:]
        matrix = np.empty((len(labels), len(labels)), dtype=np.float64)
        count = 0
        for i, row in enumerate(reader):
            assert row[0] == labels[i], 'Matrix row/column order differs'
            matrix[i] = np.asarray(row[1:], dtype=float); count += 1
        assert count == len(labels)
    selected = [i for i, label in enumerate(labels) if label in eligible]
    ids = [labels[i] for i in selected]
    assert set(ids) == eligible
    matrix = matrix[np.ix_(selected, selected)]
    assert np.isfinite(matrix).all()
    matrix = (matrix+matrix.T)/2
    np.fill_diagonal(matrix, 1)
    assert matrix.min() >= 0 and matrix.max() <= 1
    tree = linkage(squareform(1-matrix), method='average', optimal_ordering=False)
    engine = Balancer(matrix, tree, ids, max_size=80)
    groups = engine.merge(engine.initial, 'target', .78, 25, 50,
                          target_policy='gain_plus_sim', priority_weight=5, adequate_threshold=.82)
    groups = engine.merge(groups, 'rescue', .70, 25, 50, rescue_policy='similarity')
    memberships = [frozenset(ids[int(j)] for j in engine.order[s:e]) for s,e in groups]
    assert sum(map(len, memberships)) == len(ids)
    assert len(set().union(*memberships)) == len(ids)
    rows = [dict(recid=v, numeric_clade=f'clade_{i:03d}', n=len(m), locarna_eligible=len(m)>=20)
            for i,m in enumerate(memberships,1) for v in sorted(m,key=int)]
    numeric_summary = [dict(clade=f'clade_{i:03d}',numeric_clade=f'clade_{i:03d}',n=len(m),
                            locarna_eligible=len(m)>=20,members=';'.join(sorted(m,key=int)))
                       for i,m in enumerate(memberships,1)]
    # These files are finalized before any reference-membership access.
    write_csv(out/'numeric_assignments.csv', rows)
    write_csv(out/'numeric_clade_summary.csv', numeric_summary)
    write_csv(out/'input_exclusions.csv', exclusions)
    np.save(out/'average_linkage.npy', tree)
    (out/'input_ids.json').write_text(json.dumps(ids))
    sizes = list(map(len,memberships))
    report = dict(input_collection=len(records), clustered=len(ids), excluded=len(exclusions),
                  matrix_only_ids=[v for v in labels if v not in {str(r[0]) for r in records}],
                  total_clades=len(groups), retained_clades=sum(n>=20 for n in sizes),
                  small_clades=sum(n<20 for n in sizes), retained_members=sum(n for n in sizes if n>=20),
                  small_members=sum(n for n in sizes if n<20),
                  size_histogram={str(n):sizes.count(n) for n in sorted(set(sizes))},
                  parameters=dict(raw_left_min=220,raw_right_min=135,linkage='average',distance='1 - globally min-max-normalized reciprocal mean TM',max_size=80,preferred_min=25,target_size=50,stage_order=['target','rescue'],target_similarity=.78,adequate_pair_similarity=.82,priority_similarity_weight=5,rescue_similarity=.70),
                  python=sys.version,numpy=np.__version__,scipy=scipy.__version__,
                  source_paths={'fulltm_norm.csv':str(matrix_path),'2nd_result_full_recombinase_analysis.xlsx':str(workbook_path)},
                  source_sha256={'fulltm_norm.csv':sha(matrix_path),'2nd_result_full_recombinase_analysis.xlsx':sha(workbook_path)},
                  numeric_assignments_sha256=sha(out/'numeric_assignments.csv'))
    # Reference sets are opened only AFTER numeric assignments are finalized.
    if args.reference is not None:
        with args.reference.open(newline='', encoding='utf8') as f:
            ref = {r['clade']:frozenset(r['members'].split(';'))
                   for r in csv.DictReader(f) if r['locarna_eligible']=='True'}
        lookup={m:a for a,m in ref.items()}
        validation=[dict(alias=a,n=len(m),exact_match=m in memberships,numeric_clade=f'clade_{memberships.index(m)+1:03d}' if m in memberships else '') for a,m in ref.items()]
        write_csv(out/'exact_match_validation.csv',validation)
        report['exact_reference_matches']=sum(v['exact_match'] for v in validation)
        report['source_sha256']['reference_clade_summary']=sha(args.reference)
        assert len(ref)==100 and report['exact_reference_matches']==100
        assert len(groups)==140 and report['retained_clades']==100
        aliases={}; small=100
        for i,m in enumerate(memberships,1):
            if m in lookup: aliases[f'clade_{i:03d}']=lookup[m]
            else:
                assert len(m)<20
                small+=1; aliases[f'clade_{i:03d}']=letters(small)
        write_csv(out/'clade_assignments.csv',[dict(**r,clade=aliases[r['numeric_clade']]) for r in rows])
        write_csv(out/'clade_summary.csv',[dict(clade=aliases[f'clade_{i:03d}'],numeric_clade=f'clade_{i:03d}',n=len(m),locarna_eligible=len(m)>=20,members=';'.join(sorted(m,key=int))) for i,m in enumerate(memberships,1)])
        known={'A':75,'B':5,'C':25,'D':40,'E':42,'F':50,'G':56,'H':61}
        report['historical_numeric_alias_checks']={a:memberships.index(ref[a])+1==n for a,n in known.items()}
        assert all(report['historical_numeric_alias_checks'].values())
    else:
        # Numeric names keep the downstream flank/LocARNA workflow usable when
        # Clade labels are generated from the supplied inputs.
        write_csv(out/'clade_summary.csv', numeric_summary)
    (out/'validation.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2),flush=True)

if __name__=='__main__': main()
