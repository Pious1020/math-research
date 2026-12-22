"""A coloring rule turns a 3-graph into two one-point extensions of a common base.
Search binary rules by elementary bit operations, subject to Ramsey constraints.
"""
from sparse import *
from array import array
import time
def bits(l):
    return sum(int(b)<<i for i,b in enumerate(l))
PALS=[((0,0),(0,1)),((1,0),(1,1)),((0,1),(1,0))]
@cache
def restriction(i,j):
    f=tuple(C(range(i),j-1))
    return tuple(tuple(f.index(t) for t in C(q,j-1)) for q in C(range(i),j))
def around(M,i=5):
    return tuple(sum(((M>>k)&1)<<j for j,k in enumerate(q)) for q in restriction(i,4))
# bitset over truth tables for quaternary predicates
allT=(1<<(1<<16))-1
bb=[(allT//(2**(2**j)+1))<<(2**j) for j in range(16)]
def laws(pal):
    zero,one=pal
    forb=[0]*68
    for pat in range(1024):
        r=around(pat)
        L=sorted(set(r))
        for i in {0,1}:
            side={q:pal[pat>>j&1][i] for j,q in enumerate(C3)}
            for a in range(1<<len(L)):
                g={k:(a>>j)&1 for j,k in enumerate(L)}
                t=orb(dict(zip(Q4,(g[k] for k in r))),side)
                x=allT
                for k in L:x&= bb[k] if g[k] else allT^bb[k]
                forb[t]|=x
    return forb
def wants(pal):
    # for each forbidden type, which rules allow it when the pair link is constant?
    out=[[0]*68 for i in range(2)]
    for t,y,sz,pc in TYPES:
        for u,a,b,r,z,U,V in templates(y):
            if all(w in pal for w in zip(U,V)):
                mask=bits(pal.index(w) for w in zip(U,V))
                out[r][t] |= bb[mask] if z else allT^bb[mask]
    return out
def pull(F,forb,wants):
    bad,X,Y=0,0,0
    for t in F:
        bad |= forb[t]; X |= wants[0][t]; Y |= wants[1][t]
    return X&Y&~bad
if __name__=='__main__':
    import pickle
    data=[]
    for pal in PALS:
        H=laws(pal); W=wants(pal)
        valid={t:pull({t},H,W).bit_count() for t in range(60) if pull({t},H,W)}
        print(pal,'5-condition singletons',len(valid),valid,flush=True)
        lines=[set(json.loads(l.split('=')[1])) for l in (P/'../opus/code/run_nonpred2.log').read_text().splitlines() if 'SURVIVOR' in l]
        print([pull(F,H,W).bit_count() for F in lines])
        data.append((pal,H,W))
    pickle.dump(data,open('/tmp/ht-triple-data','wb'))
    print('missing',[t for t in range(60) if not any(pull({t},H,W) for _,H,W in data)])
