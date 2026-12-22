"""Check the length boundary by direct disjoint packing and by saved exhaustive outputs."""
from collections import Counter
from itertools import combinations_with_replacement, product
from math import comb,gcd,factorial
from functools import lru_cache
from pathlib import Path
from re import findall
if not __debug__: raise RuntimeError("Assertions required")


def units(m):
    return tuple(j for j in range(1,m) if gcd(j,m)==1)


def count(m,k):
    ans=len(units(m))*comb(k*m-1,(k-1)*m)
    if k>2 or m==2:
        return ans
    if m%2:
        return ans-(6 if m==3 else len(units(m))*comb(m+1,2))
    s=m//2
    return ans+(m+1)*len(units(s))*(s*(s-gcd(s,2))+2**(m-1)-2*m)


def exceptional_t(m):
    if m%2 or m<6: return set()
    s=m//2
    out=set()
    for g in units(m):
        for u in range(1,m,2):
            v=(2-u)%m
            if u!=v:
                out.add(tuple(sorted((g*x)%m for x in [2]*(m-1)+[u,v])))
        for j in range(3,m-2,2):
            out.add(tuple(sorted((g*x)%m for x in [1]*(m-j)+[s+1]*j+[s])))
    return out


def multiplicity(S):
    v=factorial(len(S))
    for c in Counter(S).values(): v//=factorial(c)
    return v


def extensions(m):
    return {t[:i]+t[i+1:] for t in exceptional_t(m) for i in range(m+1)}


def all_s(m,k):
    # Greedy test on *all* possible disjoint packings via finite DP.
    @lru_cache(None)
    def possible(t,l):
        if l==0: return True
        if len(t)<l: return False
        if len(t)>=l*m: return True
        if not t[0]: return possible(t[1:],l-1)
        if possible(t[1:],l): return True
        if sum(t)<l*m: return False
        freq=Counter(t)
        keys=list(freq)
        limits=[range(int(i==0),freq[v]+1) for i,v in enumerate(keys)]
        for take in product(*limits):
            if sum(i*v for i,v in zip(take,keys))%m: continue
            if possible(tuple(v for i,v in zip(take,keys) for _ in range(freq[v]-i)),l-1):
                return True
        return False
    total=0
    exc=extensions(m) if k==2 else set()
    us=units(m)
    seen=set()
    for s in combinations_with_replacement(range(m),(k-1)*m):
        good=not possible(s,k)
        norm=[u for u in us if sum(u*x%m or m for x in s)<k*m]
        assert good==(bool(norm) or s in exc),(m,k,s,good,norm)
        if s in exc:
            assert not norm
            seen.add(s)
        if good: total+=multiplicity(s)
    assert total==count(m,k) and seen==exc,(m,k,total,count(m,k))
    print(f"m={m:2}, k={k}, ordered count={total}, exceptional multisets={len(exc)}",flush=True)


def atoms():
    # Only finite cases used in the proof. A proper zero-sum makes a list reducible.
    for m in (4,6,8,10):
        s=m//2
        n=0
        for v in combinations_with_replacement(range(1,m),s+1):
            if sum(v)%m: continue
            reachable={0}
            for x in v[:-1]:
                if -x%m in reachable: break
                reachable.update({(a+x)%m for a in reachable})
            else:
                if any(sum(u*x%m for x in v)==m for u in units(m)): continue
                n+=1
                assert any(
                    ((w:=[u*x%m for x in v]).count(2)==s-1 and
                     sum(x%2 for x in w)==2 and sum(x for x in w if x%2)%m==2%m)
                    or (w.count(s)==1 and set(w)<= {1,s+1,s} and {1,s+1}<=set(w))
                    for u in units(m)), (m,v)
        print("Small-atom classification",m,n,"nonnormal atoms passed")


def saved():
    folder=Path(__file__).resolve().parents[1]/'sonnet-boundary'
    for path in sorted(folder.glob('exc_k2_m*.txt')):
        m=int(path.stem.split('_m')[-1])
        observed={tuple(sorted(int(x) for x,n in findall(r'(\d+)\^(\d+)',line)
                               for _ in range(int(n)))) for line in path.read_text().splitlines()
                  if line.startswith('EXC ')}
        assert observed==extensions(m),(m,observed^extensions(m))
        assert sum(map(multiplicity,observed))==sum(map(multiplicity,exceptional_t(m)))
        print("Saved multiset comparison",m,len(observed),"passed")


if __name__=="__main__":
    import sys
    atoms()
    saved()
    if "--atoms-only" not in sys.argv:
        for k,upper in [(2,9),(3,6),(4,5),(5,4)]:
            for m in range(2,upper+1):
                all_s(m,k)
