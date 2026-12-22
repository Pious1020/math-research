from unary import *
from functools import cache
import time

def valid():
    links=[table(5,3,2,x) for x in range(256)]
    small=[table(4,3,2,x)for x in range(256)]
    D=[{i&1023 for i,v in enumerate(SIX) if v==0 and i>>10==r} for r in range(32)]
    support=[[sum(1<<g for g in range(256) if links[g][j] not in D[r]) for j in range(32)]for r in range(32)]
    targets=[0]*512
    for c,v in enumerate(SIX):
        if v==0:targets[c>>6]|=1<<(c&63)
    mask=[[sum(1<<i for i in range(16) if targets[y]>>table(4,2,2,i)[j]&1) for y in range(512)] for j in range(16)]
    for H in range(32769,65536,2):
        good=(1<<256)-1
        for j,L in enumerate(seq(5,4,2)):
            good&=support[bits(H>>k&1 for k in L)][j]
            if not good:break
        if not good:continue
        if any(SIX[bits(H>>k&1 for k in L)]==0 for L in seq(6,4,2)):continue
        data={}
        for a,b in C(inds(good),2):
            hit=0
            for j,(x,y) in enumerate(zip(small[a],small[b])):
                hit|=mask[j][x|y<<4|((H>>j&1)<<8)]
            data[a,b]=65535^hit
        yield H,good,data

@cache
def avoid(a,b,x,y,k,h):
    # order ROOT A,ROOT B,z,three letters. joint bits on z (3) then others(3)
    # order on triples through root A is z-pairs, then letters.
    for i in range(4):
        if all(SIX[table(3,1,2,i)[j]|table(3,2,2,h)[j]<<3|
                table(3,2,2,x)[j]<<6|((a>>j&1)<<9)|table(3,2,2,y)[j]<<10|((b>>j&1)<<13)|
                ((k>>j&1)<<14)]!=0 for j in range(8)):return True
    return False

@cache
def block(H,k,g):
    return tuple(x for x in range(16) if all(SIX[((H>>j&1)<<14)|(w<<10)|(u<<6)|z]!=0
        for j,(u,z,w) in enumerate(zip(table(4,3,2,g),table(4,2,2,x),table(4,3,2,k)))))
def solve():
    st=time.time()
    for H,good,data in valid():
        print('testing',H,len(data),round(time.time()-st,3),flush=True)
        for a,b in sorted(data,key=lambda q:data[q].bit_count()):
            if data[a,b].bit_count()>6:break
            for k in inds(good):
                for x in block(H,k,a):
                    for y in block(H,k,b):
                        if all(not avoid(a,b,x,y,k,h) for h in inds(data[a,b])):
                            print('found',H,a,b,k,x,y,data[a,b],flush=True)
                            return
        avoid.cache_clear()
if __name__=='__main__':solve()
