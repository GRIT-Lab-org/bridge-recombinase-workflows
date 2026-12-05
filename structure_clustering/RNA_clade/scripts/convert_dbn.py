# Contributors: Zi Jia Goh and Siyou He
"""Convert all manifest result.pp files using the recovered consensus algorithm."""
import argparse, csv, json
from pathlib import Path
from consensus_core import parse_pp, consensus_and_structure

REPO=Path(__file__).resolve().parent.parent

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--manifest',type=Path,default=REPO/'work/flanks/manifest.csv')
    ap.add_argument('--locarna',type=Path,default=REPO/'work/locarna')
    ap.add_argument('--output',type=Path,default=REPO/'work/consensus')
    args=ap.parse_args()
    with args.manifest.open(newline='') as f: rows=list(csv.DictReader(f))
    if not rows: raise ValueError('Empty manifest')
    records=[];report=[]
    for row in sorted(rows,key=lambda r:(len(r['clade']),r['clade'])):
        name=row['clade']; pp=args.locarna/name/'results/result.pp'
        alignment,pairs=parse_pp(pp)
        if len(alignment)!=int(row['n']): raise ValueError(f'{name}: sequence count differs from manifest')
        if any(not (1<=i<j<=len(alignment[0])) for i,j,p in pairs): raise ValueError(f'{name}: invalid pair coordinates')
        if not pairs: raise ValueError(f'{name}: no base-pair records parsed; inspect result.pp format')
        seq,dot,n=consensus_and_structure(alignment,pairs)
        records.append((name,f'>Clade {name}\n{seq}\n{dot}\n'))
        report.append(dict(clade=name,consensus_nt=len(seq),pairs_kept=n))
    args.output.mkdir(parents=True,exist_ok=True)
    for name,record in records: (args.output/f'{name}.dbn').write_text(record)
    (args.output/'consensus.dbn').write_text(''.join(r for _,r in records))
    (args.output/'conversion.json').write_text(json.dumps(dict(algorithm='reconstructed majority + greedy nonconflicting noncrossing pairs',historical_exactness_verified=False,clades=report),indent=2))
    print(f'Converted {len(records)} clades')

if __name__=='__main__': main()
