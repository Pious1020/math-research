"""Reconstruct the saved winners, verify the polynomial and isolate all roots over Q."""
from pathlib import Path
import json
from functools import lru_cache
import sympy as s
from collections import Counter
from itertools import combinations
from fractions import Fraction

def lap(n,code):
    mask=int(code,16)
    assert mask.bit_length()<=n*(n-1)//2
    L=s.zeros(n)
    for i,(a,b) in enumerate(combinations(range(n),2)):
        if mask>>i&1:
            L[a,a]+=1; L[b,b]+=1
            L[a,b]=L[b,a]=-1
    return L

x=s.Symbol('x')
@lru_cache(None)
def intervals(coefs):
    f=s.Poly.from_list(coefs,x)
    return tuple((lo,hi) for ((lo,hi),m) in reversed(f.intervals(eps=s.Rational(1,10**24))) for _ in range(m))

def certify(n,w):
    k=w['k'];L=lap(n,w['graph'])
    assert sorted(L.diagonal(),reverse=True)==w['degrees']
    assert sum(L.diagonal())==2*w['m']
    coefs=tuple(L.charpoly(x).all_coeffs())
    r=intervals(coefs)
    assert len(r)==n
    lo,hi=[sum(t[i] for t in r[:k])-w['m']-k*(k+1)//2 for i in (0,1)]
    assert abs(float(lo)-w['gap'])<1e-9
    assert hi<=0
    return dict(**w,poly=list(map(int,coefs)),bounds=list(map(str,(lo,hi))),exactZero=lo==hi==0)

def audit(paths):
    out={}
    for path in paths:
        r=json.loads(path.read_text())
        n=r['n']; assert r['positive']==0
        assert len(r['best'])==n
        a=out.setdefault(n,dict(tested=0,ties=0,records=0,strict=[],maxima=[],seeds=[]))
        a['tested']+=r['tested'];a['ties']+=r['tiny'];a['seeds'].append(r['seed'])
        for w in r['best']:
            t=certify(n,w)
            a['records']+=1
            if t['exactZero']: a['maxima'].append(t)
        a['strict']+=r['non_threshold_strict']
    for n,a in sorted(out.items()):
        assert a['maxima']
        a['zero_records']=len(a['maxima'])
        a['maxima']=list({t['k']:t for t in a['maxima']}.values())
        a['strict']=certify(n,max(a['strict'],key=lambda w:w['gap']))
        print(n,a['tested'],a['ties'],a['records'],a['zero_records'],a['maxima'][0]['graph'],a['strict']['gap'],s.factor(s.Poly.from_list(a['strict']['poly'],x).as_expr()),flush=True)
    return out
if __name__=='__main__':
    data=audit(sorted(Path('runs').glob('*.json')))
    Path('certified.json').write_text(json.dumps(data,indent=2)+'\n')
