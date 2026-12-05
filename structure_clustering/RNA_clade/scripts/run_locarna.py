# Contributors: Zi Jia Goh and Siyou He
"""Run recovered mlocarna command per clade; logs and signatures support resume."""
import argparse, csv, hashlib, json, subprocess
from pathlib import Path

REPO=Path(__file__).resolve().parent.parent

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--manifest',type=Path,default=REPO/'work/flanks/manifest.csv')
    ap.add_argument('--output',type=Path,default=REPO/'work/locarna')
    ap.add_argument('--binary',default='mlocarna')
    ap.add_argument('--threads',type=int,default=32)
    select=ap.add_mutually_exclusive_group()
    select.add_argument('--clade',help='Run one named clade')
    select.add_argument('--index',type=int,help='Run one 1-based manifest row (job arrays)')
    ap.add_argument('--resume',action='store_true')
    args=ap.parse_args()
    if args.threads<1: raise ValueError('Threads must be positive')
    with args.manifest.open(newline='') as f: rows=list(csv.DictReader(f))
    if args.clade: rows=[r for r in rows if r['clade']==args.clade]
    if args.index is not None:
        if not 1<=args.index<=len(rows): raise ValueError('Index outside manifest')
        rows=[rows[args.index-1]]
    if not rows: raise ValueError('No selected clades')
    version=subprocess.run([args.binary,'--version'],capture_output=True,text=True,check=True).stdout.strip()
    args.output.mkdir(parents=True,exist_ok=True)
    for r in rows:
        if int(r['n'])<20: raise ValueError('Manifest contains a clade below 20')
        fasta=(args.manifest.parent/r['fasta']).resolve()
        dest=(args.output/r['clade']).resolve()
        pp=dest/'results/result.pp'; stamp=dest/'run.json'
        command=[args.binary,'--threads',str(args.threads),'--tgtdir',str(dest),str(fasta)]
        signature=dict(fasta_sha256=hashlib.sha256(fasta.read_bytes()).hexdigest(),version=version,threads=args.threads)
        if args.resume and stamp.exists() and pp.exists() and pp.stat().st_size:
            old=json.loads(stamp.read_text())
            if old.get('signature')==signature and old.get('status')=='success':
                print(f"Skipping completed {r['clade']}",flush=True);continue
        if dest.exists() and any(dest.iterdir()):
            raise FileExistsError(f'{dest} contains incomplete or different results; choose a fresh --output directory')
        dest.mkdir(parents=True,exist_ok=True)
        print(f"Running {r['clade']} (n={r['n']})",flush=True)
        with (dest/'mlocarna.log').open('w') as log:
            result=subprocess.run(command,stdout=log,stderr=subprocess.STDOUT)
        success=result.returncode==0 and pp.exists() and pp.stat().st_size>0
        stamp.write_text(json.dumps(dict(signature=signature,command=command,status='success' if success else 'failed',returncode=result.returncode),indent=2))
        if not success: raise RuntimeError(f'LocARNA failed or result.pp missing: {dest}')

if __name__=='__main__': main()
