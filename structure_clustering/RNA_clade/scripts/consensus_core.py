# Contributors: Zi Jia Goh and Siyou He
"""Recovered reconstruction: majority consensus and greedy noncrossing pairs.
Not verified against missing historical result.pp files.
"""
from collections import Counter
import re

def parse_pp(path):
    lines=path.read_text(errors='replace').splitlines()
    sequences=[]; pairs=[]; mode='sequences'
    for line in lines:
        s=line.strip()
        if not s or s.startswith('#PP') or s.startswith('#BPCUT'): continue
        if s.startswith('#SECTION BASEPAIRS'):
            mode='pairs'; continue
        if s.startswith('#END'):
            if mode=='sequences': mode='postseq'
            continue
        if s.startswith('#'): continue
        fields=s.split()
        if mode=='sequences':
            if len(fields)>=2 and re.fullmatch(r'[ACGUTNacgutn.\-]+',fields[1]):
                sequences.append(fields[1].upper().replace('T','U'))
        elif mode=='pairs':
            if len(fields)>=3:
                try:
                    i,j=int(fields[0]),int(fields[1]); p=float(fields[2])
                except ValueError: continue
                if i<j: pairs.append((i,j,p))
    if not sequences: raise ValueError(f'No alignment sequences found in {path}')
    lengths={len(s) for s in sequences}
    if len(lengths)>1: raise ValueError(f'Alignment sequence lengths differ in {path}: {lengths}')
    return sequences,pairs


def consensus_and_structure(alignment,pairs):
    consensus=[]; align_to_cons={}
    width=len(alignment[0])
    for column in range(width):
        chars=[seq[column] for seq in alignment if seq[column] in 'ACGU']
        if not chars: continue
        counts=Counter(chars)
        base=sorted(counts,key=lambda b:(-counts[b],b))[0]
        align_to_cons[column+1]=len(consensus)
        consensus.append(base)
    structure=['.']*len(consensus)
    selected=[]; taken=set()
    for a,b,weight in sorted(pairs,key=lambda p:(-p[2],p[0],p[1])):
        if a not in align_to_cons or b not in align_to_cons: continue
        i,j=align_to_cons[a],align_to_cons[b]
        if i==j or i in taken or j in taken: continue
        if any((x<i<y<j) or (i<x<j<y) for x,y in selected):
            continue
        selected.append((i,j)); taken.update((i,j))
        structure[i]='('; structure[j]=')'
    return ''.join(consensus),''.join(structure),len(selected)
