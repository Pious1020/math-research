from pairs import *
from time import time
@cache
def W(n,q):return tuple(product(range(q),repeat=n))
@cache
def index(W,q):
 return sum(q**i*x for i,x in enumerate(reversed(W)))
@cache
def seq(n,k,q):
 return tuple(tuple(index(s,q)for s in C(w,k)) for w in W(n,q))
@cache
def table(n,k,q,x):
 return tuple(bits(x>>i&1 for i in r) for r in seq(n,k,q))
def solve2(t):
    st=time()
    valid={}
    D=[{i&1023 for i,v in enumerate(SIX) if v==t and i>>10==r} for r in range(32)]
    N=0;M=0;best=(100,)
    jumps=[sum(1<<i for i,w in enumerate(table(4,2,2,j)) if w==x)for x in range(64) for j in ()]
    targets=[0]*512
    for c,v in enumerate(SIX):
        if v==t:targets[c>>6]|=1<<(c&63)
    mask=[[sum(1<<i for i in range(16) if targets[y]>>table(4,2,2,i)[j]&1) for y in range(512)] for j in range(16)]
    links=[table(5,3,2,x) for x in range(256)]
    small=[table(4,3,2,x)for x in range(256)]
    support=[[]for _ in range(32)]
    for r in range(32):
        support[r]=[sum(1<<g for g in range(256)if links[g][j] not in D[r])for j in range(32)]
    for H in range(32769,65536,2):
        good=(1<<256)-1
        for j,L in enumerate(seq(5,4,2)):
            good&=support[bits(H>>k&1 for k in L)][j]
            if not good:break
        if good.bit_count()<2:continue
        if any(SIX[bits(H>>k&1 for k in L)]==t for L in seq(6,4,2)):continue
        N+=1
        for a,b in C(inds(good),2):
            M+=1
            hit=0
            for j,(x,y) in enumerate(zip(small[a],small[b])):
                hit |=mask[j][x|y<<4|((H>>j&1)<<8)]
            if 16-hit.bit_count()<best[0]:
                best=(16-hit.bit_count(),a,b,H,hit)
                print(best,N,M,round(time()-st,2),flush=True)
            if hit==65535:return a,b,H
    print(N,M,best)
if __name__=='__main__': print(solve2(0))
