"""Certified survival probability for distinct cycle lengths under repeated powering.

The main run uses S={2}. E.g. --primes 2 3 means iterate raising to the sixth power.
Requires python-flint. The product truncation and Taylor bounds are in proof.md.
"""
import argparse
from math import factorial, gcd, prod, isqrt
from flint import arb, fmpq, ctx


def z(k, primes):
    return prod(fmpq(p**k, p**k-1) for p in primes)


def evaluate(primes=(2,), digits=120, cutoff=80, terms=150):
    assert primes and len(set(primes))==len(primes)
    assert all(p>1 and all(p%i for i in range(2,isqrt(p)+1)) for p in primes)
    D=prod(primes)
    mass=z(1,primes)
    assert cutoff>4*mass and terms>=2
    ctx.dps=digits+38
    allowed=[m for m in range(1,cutoff+1) if gcd(m,D)==1]
    K=max(terms,digits+32)
    a=[arb(1)]+[arb(z(k,primes))/factorial(k) for k in range(1,K+1)]
    f=[arb(0)]
    for k in range(1,terms+1):
        f.append(a[k]-sum(j*f[j]*a[k-j] for j in range(1,k))/k)
    assert f[1].contains(arb(mass)) or f[1].overlaps(arb(mass))
    total=arb(0)
    small=arb(2*mass)/factorial(K+1)
    for m in allowed:
        x=arb(1)/m
        y=a[-1]
        for b in reversed(a[:-1]):
            y=b+y*x
        total += (y+arb(0,small)).log()-arb(mass)*x
    for k in range(2,terms+1):
        tail=arb(k).zeta()/arb(z(k,primes))-sum(arb(1)/m**k for m in allowed)
        total += f[k]*tail
    R=4*arb(mass)
    error=R*(R/cutoff)**terms/terms/(1-R/(cutoff+1))
    total+=arb(0,error)
    value=total.exp()
    print("primes",primes,"digits",digits,"bits",ctx.prec,"cutoff",cutoff,"terms",terms)
    print("Truncation bound for the logarithmic series",error.str(7))
    print("C =", value)
    scale=10**digits
    lower=(value*scale).floor().unique_fmpz()
    assert lower is not None and value>arb(lower)/scale and value<arb(lower+1)/scale
    print(f"{lower} < 10^{digits} C < {lower+1}")
    return value


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--primes",nargs="+",type=int,default=[2])
    p.add_argument("--digits",type=int,default=120)
    p.add_argument("--cutoff",type=int,default=80)
    p.add_argument("--terms",type=int,default=150)
    args=p.parse_args()
    evaluate(args.primes,args.digits,args.cutoff,args.terms)
