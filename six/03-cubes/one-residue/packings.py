"""Test the inverse statement by exact subset packing vs integer heights.
Uses zero as an allowed sequence entry, represented by m in integer heights.
"""
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import gcd,comb
if not __debug__: raise RuntimeError('Assertions required')

def pack(m):
    @lru_cache(None)
    def recur(a):
        if sum(x or m for x in a)<m:return 0
        if 0 in a:return 1+recur(a[1:])
        first=a[0]
        # choose the multiplicities of a zero-sum block containing first
        # or omit the first term
        U=sorted(set(a))
        A=[a.count(u) for u in U]
        best=recur(a[1:])
        for T in product(range(1,A[0]+1),*(range(b+1) for b in A[1:])):
            if sum(u*t for u,t in zip(U,T))%m:continue
            b=tuple(u for u,n,k in zip(U,A,T) for _ in range(n-k))
            best=max(best,1+recur(b))
        return best
    return recur

def run(m,k):
    p=pack(m)
    U=[j for j in range(1,m) if gcd(j,m)==1]
    cases=0
    for h in range((k-1)*m+1,min(k*m,(k-1)*m+4)):
        cnt=0; tot=0
        for a in combinations_with_replacement(range(m),h):
            small=[i for i in U if sum(x*i%m or m for x in a)<k*m]
            assert len(small)==(p(a)<k),(m,k,h,a,p(a),small)
            cnt+=len(small)
            tot+=len(small)*multisetsize(a)
            cases+=1
        assert tot==len(U)*comb(k*m-1,h),(m,k,h,cnt,tot)
    print('PASS m',m,'k',k,'multisets',cases,flush=True)

def multisetsize(a):
    q=1; n=len(a)
    for t in set(a):
        j=a.count(t); q*=comb(n,j); n-=j
    return q
if __name__=='__main__':
    for k,high in [(2,8),(3,6),(4,5),(5,4),(6,4)]:
        for m in range(2,high+1):run(m,k)
