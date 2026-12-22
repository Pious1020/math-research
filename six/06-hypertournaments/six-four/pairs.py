from marked import *
from math import comb
from functools import cache

SIX=tuple(T[i] for i in range(1<<15))

@cache
def proj(n,k):
    e=subsets(n,2)
    return tuple(tuple(e.index(p) for p in C(a,2)) for a in subsets(n,k))
@cache
def restrict(n,k):
    return [tuple(bits((i>>j)&1 for j in tup) for tup in proj(n,k)) for i in range(1<<comb(n,2))]
@cache
def words4(p):
    return tuple(bits((p>>j)&1 for j in tup) for tup in restrict(4,3))
@cache
def root_table(g,h):
    return tuple(bits(g>>j&1 for j in v) + (bits(h>>j&1 for j in w)<<10) for v,w in zip(restrict(5,3),restrict(5,4)))
def force(p,u,v,h):
    return tuple((p, u, v, h))
def forced(g1,g2,H):
    t=set(range(60))
    for r in [0,3,1,2]:
        bits0=(0,63,0,63)[r]
        nums={SIX[bits0^(i if r in (1,2) else 0)^(a<<6)^(b<<10)^((H>>i&1)<<14)] for i,(a,b) in enumerate(zip(words4(g1),words4(g2)))}
        t&=nums
    return t
def check(h):
    # for any target in a catalogue with no unrooted occurrence
    base={SIX[bits((h>>j)&1 for j in u)] for u in restrict(6,4)}
    root=[set(SIX[z] for z in root_table(g,h)) for g in range(256)]
    ok={}
    for u in range(256):
        if len(root[u])>50:continue
        for v in range(u):
            for t in forced(u,v,h)-base-root[u]-root[v]:
                ok[t]=(u,v,h)
    return ok

if __name__=='__main__':
    import time
    st=time.time()
    for h in (0,2**64-1):
        d=check(h)
        print(h,len(d),d,round(time.time()-st,3),flush=True)
