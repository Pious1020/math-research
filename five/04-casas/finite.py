"""Exact search over centered split polynomials by multiplicity, in prime fields."""
from itertools import combinations_with_replacement
from math import comb
import json,sys
from pathlib import Path

def test(p):
    full=(1<<11)-1
    hist=[0]*12;seen=0;sol=0;examples=[]
    for rest in combinations_with_replacement(range(p),10):
        last=(-sum(rest))%p
        if last<rest[-1]:continue
        roots=(0,)+rest+(last,)
        seen+=1
        if not last:continue
        # polynomial coefficients at a via product of ((x-a)+(a-r)).
        mask=0;support=sorted(set(roots));witness={}
        for a in support:
            v=[1]
            for r in roots:
                d=a-r
                v=[(d*t+u)%p for t,u in zip(v+[0],[0]+v)]
            assert v[0]==0 and v[11]==(12*a)%p
            for k in range(1,12):
                if not v[k]:
                    mask|=1<<(k-1);witness.setdefault(k,a)
        hist[mask.bit_count()]+=1
        if mask==full:
            sol+=1
            if len(examples)<5:examples.append(dict(roots=roots,common=witness))
    return dict(p=p,centered_split=seen,nonpure_hasse=sol,nonpure_histogram=hist,examples=examples)
if __name__=='__main__':
    for p in map(int,sys.argv[1:] or [5,7,11,13]):
        d=test(p);print(p,d['centered_split'],d['nonpure_hasse'],d['examples'][:1],flush=True)
        Path(f'split-{p}.json').write_text(json.dumps(d,indent=2)+'\n')
