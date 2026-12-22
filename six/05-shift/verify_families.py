"""Stand-alone certificate verifier, python-flint 0.9.0.

No search files, MILP output or conditional prime conjecture is read.
"""
import csv
from collections import Counter
from pathlib import Path
from math import gcd, prod

import flint
from flint import fmpz


def prime(p):
    if p<2 or not fmpz(p).is_prime():
        raise ValueError(f"not prime {p}")
    return p


def sigma_product(core, a, b):
    f=[(prime(int(p)),int(e)) for p,e in fmpz(core).factor()]
    assert all(e>=1 for _,e in f)
    assert prod(p**e for p,e in f)==core
    u=prod(sum(p**i for i in range(e+1)) for p,e in f)
    f.extend([(prime(a),1),(prime(b),1)])
    assert len({p for p,e in f})==len(f)
    return u,prod(sum(p**i for i in range(e+1)) for p,e in f)


def check(x):
    h,k,A,B,t,n=x[:6]
    assert 1<=h<=64 and 1<=k<=6 and min(A,B,n)>0
    g=gcd(A,B)
    assert h%g==0 and gcd(h//g,(A//g)*(B//g))==1
    assert (h//g+A//g-B//g)%2==0
    assert len(x)==14
    L=list(zip(x[6::2],x[7::2]))
    assert len(set(L))==4 and all(m>0 and gcd(m,c)==1 for m,c in L)
    for p in (2,3):
        assert any(all((m*i+c)%p for m,c in L) for i in range(p))
    # Each product is a quadratic, in descending coefficient order.
    def poly(i,offset):
        (m,c),(u,d)=L[i:i+2]
        c+=offset
        d+=offset
        return m*u,m*d+u*c,c*d
    for offset in (0,1):
        delta=[B*b-A*a for a,b in zip(poly(0,offset),poly(2,offset))]
        assert delta==[0,0,(1-offset)*h]
    p,q,r,s=[m*t+c for m,c in L]
    assert len({p,q,r,s})==4 and gcd(p*q*r*s,A*B)==1
    assert n==A*p*q and n+h==B*r*s
    u,left=sigma_product(A,p,q)
    v,right=sigma_product(B,r,s)
    assert v*A==k*B*u and right==k*left
    return (h,k),(p,q,r,s)


def main():
    if not __debug__:raise ValueError('Enable Python assertions')
    print('python-flint',flint.__version__,'FLINT',flint.__FLINT_VERSION__)
    data={}
    primes=set()
    with Path(__file__).with_name('families.csv').open() as stream:
        reader=csv.reader(stream)
        assert next(reader)=='h k A B t n P1_m P1_c P2_m P2_c Q1_m Q1_c Q2_m Q2_c'.split()
        for row in reader:
            vals=tuple(map(int,row))
            pair,ps=check(vals)
            assert pair not in data
            data[pair]=vals
            primes.update(ps)
    for k in range(1,7):
        hs=sorted(h for h,j in data if j==k)
        print('k',k,'count',len(hs),'shifts',*hs)
    assert all((h,2) in data for h in range(1,65))
    print('Distinct pairs',len(data),'of 384')
    print('Distinct moving primes',len(primes),'including',sum(p>=2**64 for p in primes),'at least 2^64')
    longest=max(data.values(),key=lambda w:w[5])
    print('Largest example has',len(str(longest[5])),'digits at h,k',*longest[:2])
    print('All fixed factors, identities, local conditions, primes and examples passed.')


if __name__=='__main__':
    main()

