"""Search the two-level blowup obstruction via necessary module conditions."""
import itertools as it
import json
from pathlib import Path
from functools import cache
from collections import Counter

here=Path(__file__).parent
types=json.loads((here/'../opus-classify/types.json').read_text())['3_6']


def sign(a):
    return sum(x>y for i,x in enumerate(a) for y in a[i+1:])%2


@cache
def ix(n,d):
    return {x:i for i,x in enumerate(it.combinations(range(n),d))}


def omega(c,n,*a):
    return (c>>ix(n,len(a))[tuple(sorted(a))]&1)^sign(a)


def flat(c,n):
    return [(i,j) for i in range(n) for j in range(n) if i!=j and
            all(omega(c,n,i,j,k)==0 for k in range(n) if k not in (i,j))]


@cache
def canon_t(c,n):
    return min(sum(omega(c,n,*s)<<j for j,s in enumerate(it.combinations(p,2))) for p in it.permutations(range(n)))


def modules(c,n):
    V=set(range(n))
    for r in range(2,n-1):
        for B in it.combinations(range(n),r):
            A=tuple(sorted(V-set(B)))
            if any(len({omega(c,n,v,w,u) for u in B})>1 for v,w in it.combinations(A,2)):
                continue
            words=Counter(sum(omega(c,n,z,*q)<<i for i,q in enumerate(it.combinations(B,2))) for z in A)
            for word,cnt in words.items():
                if cnt>=len(A)-1:
                    yield (r,canon_t(word,r))


@cache
def subtournaments(c,m):
    return set((r,canon_t(sum(omega(c,m,*q)<<i for i,q in enumerate(it.combinations(B,2))),r))
               for r in range(2,m+1) for B in it.combinations(range(m),r))


def first(n=6):
    m=n-2
    choices=sorted({canon_t(c,m) for c in range(1<<(m*(m-1)//2))})
    print("tournament choices",choices)
    cnt=Counter()
    ok={}
    for i,c in enumerate(types):
        if i==0 or not flat(c,n):continue
        obs=set(modules(c,n))
        pick=next((w for w in choices if not obs & subtournaments(w,m)),None)
        cnt[pick]+=1
        ok[c]=pick
    print(cnt)
    print("failure reasons",Counter(tuple(sorted(set(r for r,w in modules(c,n)))) for c in ok if ok[c] is None))
    return ok


if __name__=="__main__":
    ok=first()
    print("left",len([c for c,w in ok.items() if w is None]))
