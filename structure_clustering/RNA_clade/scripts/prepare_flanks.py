# Contributors: Zi Jia Goh and Siyou He
"""Export 205 nt immediately upstream + first 50 nt CDS for eligible clades."""
import argparse, csv, json, re
from pathlib import Path
import openpyxl

REPO=Path(__file__).resolve().parent.parent

def extract(upstream, cds):
    up=re.sub(r'\s+','',str(upstream or '')).upper().replace('T','U')
    cds=re.sub(r'\s+','',str(cds or '')).upper().replace('T','U')
    if len(up)<205 or len(cds)<50: raise ValueError('Insufficient upstream/CDS sequence')
    seq=up[-205:]+cds[:50]
    if set(seq)-set('ACGUN'): raise ValueError('Unexpected nucleotide symbol')
    return seq

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--workbook',type=Path,default=REPO/'input/2nd_result_full_recombinase_analysis.xlsx')
    ap.add_argument('--summary',type=Path,default=REPO/'work/clustering/clade_summary.csv')
    ap.add_argument('--output',type=Path,default=REPO/'work/flanks')
    args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    with args.summary.open(newline='') as f: groups=list(csv.DictReader(f))
    wb=openpyxl.load_workbook(args.workbook,read_only=True,data_only=True)
    records={}
    for row in list(wb['SUMMARY'].values)[1:]:
        rid=str(row[0])
        if rid in records: raise ValueError(f'Duplicate ID {rid}')
        records[rid]=row
    wb.close()
    manifest=[];seen=set()
    for r in groups:
        n=int(r['n'])
        if n<20: continue
        members=r['members'].split(';')
        if len(set(members))!=n or seen.intersection(members): raise ValueError('Invalid/overlapping clade membership')
        seen.update(members)
        fasta=args.output/f"{r['clade']}.fa"
        lines=[]
        for rid in sorted(members,key=int):
            row=records[rid]
            lines.append(f'>{rid}\n{extract(row[6],row[2])}\n')
        fasta.write_text(''.join(lines))
        manifest.append(dict(clade=r['clade'],n=n,fasta=fasta.name))
    with (args.output/'manifest.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['clade','n','fasta']);w.writeheader();w.writerows(manifest)
    (args.output/'extraction.json').write_text(json.dumps(dict(upstream_nt=205,cds_nt=50,total_nt=255,clades=len(manifest),entries=len(seen),sequence_orientation='workbook sequences as supplied; no reverse complement'),indent=2))
    print(f'Wrote {len(manifest)} FASTAs containing {len(seen)} sequences')

if __name__=='__main__': main()
