"""Exact clique decision, normalized by minimum. Python integers are bitsets."""
from math import gcd,lcm
from itertools import combinations
from pathlib import Path
import argparse,json,time

def graph(H):
    verts=[(p,q) for p in range(2,H+1) for q in range(1,p) if gcd(p,q)==1]
    adj=[0]*len(verts)
    for j,(r,s) in enumerate(verts):
        nb=0
        for i,(p,q) in enumerate(verts[:j]):
            if max(p*s,q*r)<=H*gcd(p,r)*gcd(q,s):
                nb|=1<<i; adj[i]|=1<<j
        adj[j]=nb
    order=sorted(range(len(verts)),key=lambda i:(-adj[i].bit_count(),verts[i]))
    nv=[verts[i] for i in order]
    perm=[0]*len(adj)
    for i,k in enumerate(order):perm[k]=1<<i
    def remap(bits):
        x=0
        while bits:
            b=bits&-bits
            x|=perm[b.bit_length()-1];bits^=b
        return x
    return nv,[remap(adj[i]) for i in order]

def color(P,adj):
    order=[];bounds=[];c=0
    while P:
        Q=P;c+=1
        while Q:
            b=Q&-Q;i=b.bit_length()-1;P^=b;Q^=b
            Q&=~adj[i]
            order.append(i);bounds.append(c)
    return order,bounds

def solve(H):
    t=time.perf_counter();V,G=graph(H);nodes=prunes=0
    root_colors=0
    def visit(P,r):
        nonlocal nodes,prunes,root_colors
        nodes+=1
        if r==0:return []
        if P.bit_count()<r:return None
        order,bound=color(P,G)
        if nodes==1:root_colors=bound[-1]
        for i,c in zip(reversed(order),reversed(bound)):
            if c<r:
                prunes+=1
                return None
            x=visit(P&G[i],r-1)
            if x is not None:return [i]+x
            P^=1<<i
        return None
    sol=visit((1<<len(G))-1,H)
    a=[]
    if sol is not None:
        d=lcm(*(V[i][1] for i in sol))
        a=sorted([d]+[d*V[i][0]//V[i][1] for i in sol])
        assert len(set(a))==H+1 and all(y//gcd(x,y)<=H for x,y in combinations(a,2))
    return dict(n=H+1,vertices=len(V),edges=sum(x.bit_count() for x in G)//2,root_colors=root_colors,nodes=nodes,prunes=prunes,counterexample=a,seconds=round(time.perf_counter()-t,5))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--lo',type=int,default=2);ap.add_argument('--hi',type=int,default=50)
    args=ap.parse_args()
    for n in range(args.lo,args.hi+1):
        r=solve(n-1);print(json.dumps(r),flush=True)
        if r['counterexample']:break
