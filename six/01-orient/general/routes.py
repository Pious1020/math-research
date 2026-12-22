"""Check which extremal paths pass through a given edge at the root."""
from kernel import *


def demands(o,m):
    n=len(o)
    demands=set()
    for i,j in it.product(range(n), repeat=2):
        if m[i][j] != n-1:continue
        order=sorted(range(n),key=m[i].__getitem__)
        assert sorted(m[i])==list(range(n))
        pos=order.index(0)
        demands.add((order[pos-1] if pos else 0,order[pos+1] if pos<n-1 else 0))
    return tuple(sorted(demands))


def choices(g):
    return sorted(set(demands(o,m) for o,m in strong(g)))


def score(g,d):
    return (sum(u*v==0 for u,v in d),len(d),-sum(x in g.multi for uv in d for x in uv))


def best(g):
    return min(choices(g), key=lambda d:score(g,d))


if __name__=='__main__':
    cases=obstructions()
    for i,g in enumerate(cases):
        if not g.multi and len(g.edges)<g.n+2 or g.n==4:continue
        d=best(g)
        print(i,g.n,len(g.edges)-g.n,g.multi,d,'**' if score(g,d)!=(0,1,-len(g.multi)) else '')
