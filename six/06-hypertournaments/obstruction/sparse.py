"""Finite templates for the sparse Ramsey argument at arity 4."""
from itertools import combinations as C, permutations, product
from functools import cache
from collections import Counter, defaultdict
from pathlib import Path
from probe import sign, templates,C4
import json
P=Path(__file__).resolve().parent
TYPES=[tuple(map(int,l.split()[:4])) for l in (P/'../opus/code/types6.txt').read_text().splitlines() if not l.startswith("LIN")]
def classes():
    ret={}
    for t,y,sz,pc in TYPES:
        orbit={sum(sign(tuple(p[i] for i in q),y)<<j for j,q in enumerate(C4)) for p in permutations(range(6))}
        assert min(orbit)==y and not (orbit & ret.keys()) and len(orbit)==sz
        assert bool(list(templates(y))) != bool(pc)
        ret.update(dict.fromkeys(orbit,t))
    assert len(ret)==32768
    return ret
T=classes()
def orb(base,side=None):
    if side is None:
        return T[sum(base[e]<<i for i,e in enumerate(C4))]
    return T[sum((side[e[1:]] if e[0]==0 else base[e])<<i for i,e in enumerate(C4))]
@cache
def b6(g,other):
    R={orb(dict.fromkeys(C4,g))}
    if other:
        for f in C4:
            x=dict.fromkeys(C4,g)
            x[f]=1-g
            R.add(orb(x))
            for u in C4:
                if len(set(f)&set(u))==2:
                    R.add(orb(x|{u:1-g}))
    return frozenset(R)
C3=tuple(C(range(1,6),3)); Q4=tuple(C(range(1,6),4))
@cache
def basic(g,s,has):
    x=dict.fromkeys(Q4,g)
    R=set()
    for k in range(4 if has else 1):
        for u in C(C3,k):
            if k==3 and len(set().union(*u))<5:continue
            y=dict.fromkeys(C3,s)
            y.update(dict.fromkeys(u,1-s))
            R.add(orb(x,y))
    return frozenset(R)
@cache
def full(g,s,has,t,h):
    x=dict.fromkeys(Q4,g)
    R=set()
    for q in Q4:
        y=dict.fromkeys(C3,s)
        y.update(dict(zip(C(q,3),h)))
        xx=x|{q:t}
        R.add(orb(xx,y))
        if has:
            for u in C3:
                if set(u)<=set(q):continue
                R.add(orb(xx,y|{u:1-s}))
    return frozenset(R)
def needs(g,a,b,u,v):
    R=b6(g,any(t!=g for t,_,_ in (u,v)))
    for i,s in [(1,a),(2,b)]:
        has=any((1-s) in h[i] for h in (u,v))
        R=R|basic(g,s,has)
        for h in (u,v):
            R=R|full(g,s,has,h[0],h[i])
    return R
def pref(p):
    return (p[4],p[5],p[6])
def differ(a,b,u,v):
    return a!=b or any(h[1]!=h[2] for h in (u,v))
def per_type():
    out={}
    for t,y,sz,pc in TYPES:
        if pc:continue
        temp=list(templates(y))
        U={pref(p) for p in temp if p[3]==0}
        V={pref(p) for p in temp if p[3]==1}
        good={}
        for g,a,b in product(range(2),repeat=3):
            for u,v in product(U,V):
                if not differ(a,b,u,v):continue
                R=needs(g,a,b,u,v)
                if t not in R:good[R]=(g,a,b,u,v)
        out[t]={k:v for k,v in good.items() if not any(h<k for h in good)}
    return out
if __name__=='__main__':
    out=per_type()
    print('singleton excluded',sum(bool(v) for v in out.values()),'leaves',[t for t,v in out.items() if not v])
    print('unaffected by arbitrary PC at level 6',[t for t,v in out.items() if any(max(q)<60 for q in v)])
    for s in [0,1]:
        for g in (0,1):
            print('basics',s,g,sorted(basic(g,s,1)))
    print('example X59',sorted(min(out[59],key=len)))
    for i,y in enumerate(sorted(set(l for f in (P/'../opus/code').glob('run_nonpred*.log') for l in f.read_text().splitlines() if 'SURVIVOR' in l))):
        F=set(json.loads(y.split('=')[1]))
        reject=[t for t in sorted(F) if t in out and any(not q&F for q in out[t])]
        if reject:print(i,min(F),len(F),'reject on',reject)
        else:print(i,min(F),len(F),'OPEN')
