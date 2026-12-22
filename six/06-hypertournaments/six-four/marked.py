from itertools import combinations as C, product, permutations
from collections import Counter
from functools import cache
from pathlib import Path
import sys, json
H=Path(__file__).resolve().parent
sys.path.append(str(H.parent/'obstruction'))
from sparse import T,TYPES,pref,templates
from math import comb

def subsets(v,k):return tuple(C(range(v),k))
def bits(it):return sum(b<<i for i,b in enumerate(it))
def join(it):return sum(1<<i for i in it)
def inds(v):
 while v:
    b=v&-v
    yield b.bit_length()-1
    v-=b

PATS=[i for i in range(16) if i.bit_count()<=2]
SIZE=1<<len(PATS)
ALL=(1<<SIZE)-1
truth={i:(ALL//(1+(1<<2**j)))<<2**j for j,i in enumerate(PATS)}
T5=subsets(5,3)
T6=subsets(6,3)
Q5=subsets(5,4)
Q6=subsets(6,4)
in5=[tuple(T5.index(t) for t in C(q,3)) for q in Q5]
in6=[tuple(T6.index(t) for t in C(q,3)) for q in Q6]

def mixed(tiles,indices):
    return tuple(bits(tiles>>k&1 for k in quad) for quad in indices)
@cache
def all5(mt):
    # bitset of rules for each possible 5-bit base
    R=mixed(mt,in5)
    out=[]
    for b in range(32):
        mask=ALL
        for i,t in enumerate(R):
            if t not in truth:
                mask=0;break
            mask&=truth[t] if b>>i&1 else ~truth[t]
        if mask:out.append((b,mask))
    return out
@cache
def rooted0(defbit,opts):
    bad=[0]*68
    choices=set(opts)-{(0,defbit)}
    for num in range(4):
        for A in C(range(10),num):
            for vals in product(choices,repeat=num):
                mt=sum(m<<j for j,(m,b) in zip(A,vals))
                rt=(1023*defbit)^sum((defbit^b)<<j for j,(m,b) in zip(A,vals))
                if any(len(set(q)&set(A))>2 for q in in5):continue
                for g,mask in all5(mt):
                    bad[T[rt+(g<<10)]]|=mask
    return bad
@cache
def full5(mt,quad,bit):
    R=mixed(mt,in5)
    out=[]
    for b in range(32):
        if b>>quad&1!=bit:continue
        mask=ALL
        for i,t in enumerate(R):
            if i==quad:continue
            if t not in truth:mask=0;break
            mask&=truth[t] if b>>i&1 else ~truth[t]
        if mask:out.append((b,mask))
    return out
@cache
def rooted1(defbit,opts,fullbit,pattern,fp):
    bad=[0]*68
    act=set(opts)-{(0,defbit)}
    for k,Q in enumerate(in5):
        mt=sum(((fp>>i)&1)<<j for i,j in enumerate(Q))
        rt=(1023*defbit)^sum((defbit^b)<<j for b,j in zip(pattern,Q))
        for i in [-1]+[i for i in range(10) if i not in Q]:
            for m,b in (act if i>=0 else [(0,defbit)]):
                z=mt if i<0 else mt|(m<<i)
                y=rt if i<0 else rt^((defbit^b)<<i)
                for g,mask in full5(z,k,fullbit):
                    bad[T[y+(g<<10)]]|=mask
    return bad

@cache
def typed(t):
    temp=list(templates(TYPES[t][1]))
    U=tuple(sorted({pref(p) for p in temp if p[3]==0}))
    V=tuple(sorted({pref(p) for p in temp if p[3]==1}))
    return U,V

def choices(t,mod='ab'):
 U,V=typed(t)
 for a,b in product(range(2),repeat=2):
    for u,v in product(U,V):
        if a==b and all(f[1]==f[2] for f in (u,v)):continue
        pairs=sorted(set(zip(u[1]+v[1],u[2]+v[2]))-{(a,b)})
        if mod=='all':sets=[set(pairs)|{(a,b)}]
        elif mod=='ab':sets=[{p for p in pairs if p[side]!=d} for side,d in enumerate([a,b])]+[set(pairs)]
        else:sets=[{pairs[i] for i in inds(j)} for j in range(1<<len(pairs))]
        for mset in sets:
            flags=[bits(int(p in mset) for p in zip(q[1],q[2])) for q in (u,v)]
            possible=ALL
            for side,y in enumerate([a,b],1):
                o=tuple(sorted(set((int(p in mset),p[side-1])for p in zip(u[1]+v[1],u[2]+v[2]))))
                possible&=~rooted0(y,o)[t]
                if not possible:break
                for f,fp in zip((u,v),flags):
                    possible&=~rooted1(y,o,f[0],f[side],fp)[t]
                    if not possible:break
                if not possible:break
            if possible:yield possible,(a,b,u,v,*flags)

def survey(mod='ab'):
    out={}
    for t in range(60):
        z=next(choices(t,mod),None)
        if z:out[t]=z
    print(mod,'root-safe',len(out),sorted(out),flush=True)
if __name__=='__main__':
 for key in ['all','ab','personal']:survey(key)
