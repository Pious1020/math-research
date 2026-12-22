"""Verify the explicit sigma data with proven primes (python-flint 0.9.0)."""
from collections import Counter
from functools import cache
from math import prod, gcd
from pathlib import Path
import csv
import flint
from flint import fmpz

ROOT = Path(__file__).resolve().parent

@cache
def check_prime(p):
    if not fmpz(p).is_prime():
        raise ValueError(f'nonprime {p}')
    return p

@cache
def sigma(n):
    fac = [(check_prime(int(p)),e) for p,e in fmpz(n).factor()]
    assert n == prod(p**e for p,e in fac)
    return prod((p**(e+1)-1)//(p-1) for p,e in fac)

def pair(a,p,q):
    assert p != q and gcd(a,p*q) == 1
    return a*p*q, sigma(a)*(check_prime(p)+1)*(check_prime(q)+1)

def main():
    print('python-flint',flint.__version__,'FLINT',flint.__FLINT_VERSION__)
    rows = list(csv.DictReader((ROOT/'sonnet/out/explicit_solutions.csv').open()))
    seen = set()
    cnt = Counter()
    large = set()
    small = {}
    all_primes = set()
    for r in rows:
        h,k,A,B,n,N,p,q,u,v = (int(r[x]) for x in 'h k A B n N P1 P2 Q1 Q2'.split())
        assert min(h,k,n,N,A,B) >= 1
        x,sx = pair(A,p,q)
        y,sy = pair(B,u,v)
        assert n == x and N == y and y-x == h and sy == k*sx
        assert (h,k,n) not in seen
        seen.add((h,k,n))
        cnt[h,k] += 1
        all_primes.update((p,q,u,v))
        large.update(z for z in (p,q,u,v) if z >= 2**64)
        if n < small.get((h,k),(n+1,))[0]:
            small[h,k] = n,A,p,q,B,u,v,sx,sy
    print(len(rows),'verified instances;',len(cnt),'pairs, per k:',
          sorted(Counter(k for h,k in cnt).items()))
    print(len(all_primes),'distinct moving primes;',len(large),'at least 2^64; largest',max(all_primes))
    for h,k in [(1,j) for j in range(2,7)]+[(2,3)]:
        n,A,p,q,B,u,v,sx,sy = small[h,k]
        print(f'h={h} k={k} n={n} = {A} * {p} * {q}; n+h = {B} * {u} * {v}; sigma(n)={sx}; sigma(n+h)={sy}')
    n = 14182439039
    assert check_prime(n) and sigma(n+1) == 5*sigma(n)
    print('Supplied h=1 k=5 n=',n,'sigma(n)=',sigma(n),'sigma(n+1)=',sigma(n+1))
    print('PASS')
if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    main()
