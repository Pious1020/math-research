"""Explore the rooted cores in an arbitrary-diameter extremal problem."""
import itertools as it
from collections import Counter
from functools import lru_cache
from pathlib import Path
import subprocess, os
from typing import NamedTuple


class Graph(NamedTuple):
    # zero is the root
    n: int
    edges: tuple
    multi: tuple = ()
    def __repr__(self):
        return str(self.n)+':'+','.join(str(i)+'.'+str(j) for i,j in self.edges)+'/'+','.join(map(str,self.multi))


def normalize(n, edges, multi=()):
    return Graph(n, tuple(sorted(tuple(sorted(pair)) for pair in edges)), tuple(sorted(multi)))


@lru_cache(None)
def neigh(n, edges):
    adj = [set() for _ in range(n)]
    for u,v in edges:
        adj[u].add(v)
        adj[v].add(u)
    return adj


def canonical(g):
    n,edges,multi=g
    adj=neigh(n,edges)
    labels=[(i>0, i in multi, len(adj[i])) for i in range(n)]
    for step in range(n):
        lookup = {v:k for k,v in enumerate(sorted(set(labels)))}
        new=[(lookup[labels[i]], tuple(sorted(lookup[labels[j]] for j in adj[i]))) for i in range(n)]
        if len(set(new))==len(lookup):break
        labels=new
    parts=[[v for v in range(n) if labels[v]==l] for l in sorted(set(labels))]
    assert parts[0]==[0]
    return min(relabel(g, list(it.chain(*p))) for p in it.product(*(it.permutations(part) for part in parts)))


def relabel(g, order):
    inv = {v:i for i,v in enumerate(order)}
    return normalize(g.n, [(inv[u],inv[v]) for u,v in g.edges], [inv[x] for x in g.multi])


def geng():
    path=os.environ.get("GENG","/tmp/five-deps-20261219/nauty2_9_3/geng")
    for n in range(3,11):
        data=subprocess.check_output([path,"-cq","-d2",str(n),f"{n}:{n+2}"])
        for line in data.splitlines():
            assert line[0]==63+n
            pairs=[(i,j) for j in range(n) for i in range(j)]
            yield Graph(n,tuple(p for k,p in enumerate(pairs) if (line[1+k//6]-63)>>(5-k%6)&1))


def ears():
    # A connected bridgeless graph with e-v <= 2 begins with a cycle
    # and uses at most two further ears.  An ear may return to its start.
    level = {normalize(n, [(v, (v+1)%n) for v in range(n)]) for n in range(3,11)}
    for count in range(3):
        yield from level
        if count == 2:
            break
        nxt = set()
        for g in level:
            for a,b in it.combinations_with_replacement(range(g.n), 2):
                for k in range(11-g.n):
                    if a == b and k<2 or not k and (a,b) in g.edges:
                        continue
                    path = [a]+list(range(g.n,g.n+k))+[b]
                    nxt.add(normalize(g.n+k, g.edges+tuple(zip(path,path[1:]))))
        level = nxt


def components(source=ears):
    # Vertex 0 always exempt from the degree-2 triangle rule.
    yield Graph(1,())
    for g in source():
        n=g.n
        adj=neigh(n,g.edges)
        exceptional = {v for v in range(n) if len(adj[v])==2 and not adj[v]&adj[next(iter(adj[v]))]}
        if len(exceptional)>3:continue
        if not strong_exists(g):continue
        for root in range(n):
            req=exceptional-{root}
            if not req<=adj[root] or len(req)>2:continue
            for k in range(3-len(req)):
                for extra in it.combinations(adj[root]-req,k):
                    t=Graph(n,g.edges,tuple(req|set(extra)))
                    yield canonical(relabel(t,[root]+[v for v in range(n) if v!=root]))


def strong_exists(g):
    adj=neigh(g.n,g.edges)
    for u,v in g.edges:
        seen={u}; stack=[u]
        while stack:
            x=stack.pop()
            for y in adj[x]-seen:
                if x==u and y==v:continue
                seen.add(y);stack.append(y)
        if len(seen)<g.n:return False
    return True


joins = {}

def orientations(g):
    if g in joins:
        a,b = joins[g]
        for (i, _), (j, _) in it.product(strong(a), strong(b)):
            out = list(i)+[val<<a.n for val in j]
            out[0] |= 1<<a.n
            out[a.n] |= 1
            yield tuple(out)
        return
    fixed=[0]*g.n
    for v in g.multi:
        fixed[0]|=1<<v
        fixed[v]|=1
    free=[(u,v) for u,v in g.edges if u or v not in g.multi]
    for mask in range(1<<len(free)):
        out=fixed[:]
        for k,(u,v) in enumerate(free):
            if mask>>k&1:u,v=v,u
            out[u]|=1<<v
        if all(out) or g.n==1:yield tuple(out)


def distances(out):
    n=len(out)
    rows=[]
    for i in range(n):
        dist=[n]*n
        dist[i]=0
        queue=[i]
        for u in queue:
            nb=out[u]
            while nb:
                v=(nb&-nb).bit_length()-1
                if dist[v]>=n:
                    queue.append(v)
                    dist[v]=dist[u]+1
                nb&=nb-1
        if len(queue)<n:return None
        rows.append(dist)
    return rows


@lru_cache(None)
def strong(g):
    return [(o,m) for o in orientations(g) if (m:=distances(o)) is not None]


def easy(g):
    return any(max(map(max,m))<g.n-1 for o,m in strong(g))


def attach(g, h):
    off=g.n
    joined = normalize(g.n+h.n, list(g.edges)+[(off+i,off+j) for i,j in h.edges]+[(0,off)],g.multi+(off,))
    joins[joined] = (g,h)
    return joined


def obstructions():
    cs=set(components())
    rem=sorted(g for g in cs if not easy(g))
    print("components",len(cs),"hard",len(rem))
    branches=[g for g in rem if not g.multi]
    print("branches",len(branches))
    all_cases=set(rem)
    for root in rem:
        if len(root.multi)<2:
            for branch in branches:
                all_cases.add(attach(root,branch))
        if root.n==1:
            for a,b in it.combinations_with_replacement(branches,2):
                all_cases.add(attach(attach(root,a),b))
    print("combined",len(all_cases))
    hard=sorted(g for g in all_cases if g.n>=4 and not easy(g))
    return hard


if __name__=="__main__":
    cases=obstructions()
    print("hard",len(cases),Counter((g.n,len(g.multi)) for g in cases))
    for g in cases:
        mlen=len(g.edges)-g.n
        rad=min(max(max(m[0]),max(row[0] for row in m)) for _,m in strong(g))
        print(g, "excess",mlen,"root slack",g.n-1-rad,"orients",len(strong(g)))
