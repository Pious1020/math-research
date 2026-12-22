"""Explicit solutions from Proposition I (four linear forms) for a core pair (A,B).

    n = A*P1*P2,  n+h = B*Q1*Q2,  P1=a1 u-1, P2=a2 w-1, Q1=b1 u-1, Q2=b2 w-1,
    A a1 a2 = B b1 b2,   beta u + gamma w = delta,  beta=A a1-B b1, gamma=A a2-B b2, delta=h+A-B.
Requires sigma(B) A = k sigma(A) B.  All primes are proved with FLINT (fmpz.is_prime).
"""
import sys, time, json
from math import gcd, isqrt
import numpy as np
from sympy import primerange
from flint import fmpz

SIEVE_P = list(primerange(2, 5000))

def factor_int(n):
    return {int(p): int(e) for p, e in fmpz(n).factor()}

def sigma(n):
    r = 1
    for p, e in factor_int(n).items():
        r *= (p**(e+1)-1)//(p-1)
    return r

def divisors(f):
    ds = [1]
    for p, e in f.items():
        ds = [d*p**i for d in ds for i in range(e+1)]
    return ds

def line_solve(beta, gamma, delta):
    g = gcd(abs(beta), abs(gamma))
    if delta % g: return None
    m = abs(gamma)//g; n_ = abs(beta)//g
    u0 = 0 if m == 1 else ((delta//g)*pow((beta//g) % m, -1, m)) % m
    w0, r = divmod(delta-beta*u0, gamma)
    assert r == 0
    need = max(0, -(-(1-u0)//m), -(-(1-w0)//n_))
    return u0+m*need, w0+n_*need, m, n_

def make_forms(a1, a2, b1, b2, u0, w0, m, n_):
    return [(a1*m, a1*u0-1), (a2*n_, a2*w0-1), (b1*m, b1*u0-1), (b2*n_, b2*w0-1)]

def admissible(fs):
    for c, d in fs:
        if c <= 0 or gcd(c, d) != 1: return False
    if len(set(fs)) < 4: return False
    for p in (2, 3):
        if not any(all((c*s+d) % p for c, d in fs) for s in range(p)): return False
    for p in SIEVE_P[2:60]:   # small extra safety; proof says p>=5 is automatic only when forms are prim/distinct mod p
        if not any(all((c*s+d) % p for c, d in fs) for s in range(p)): return False
    return True

def candidate_forms(A, B, h, bmax=12, limit=40):
    """Tuples (a1,a2,b1,b2) with A a1 a2 = B b1 b2 and beta*gamma<0.  Opposite signs force a1<b1 (or a2<b2),
    so after ordering (b1,b2) over all ordered pairs only a1 in [1,b1) needs testing."""
    g0 = gcd(A, B); Ap = A//g0; Bp = B//g0
    res = []
    for b1 in range(1, bmax+1):
        for b2 in range(1, bmax+1):
            N = b1*b2*Bp
            if N % Ap: continue
            M = N//Ap
            for a1 in range(1, b1):
                if M % a1: continue
                a2 = M//a1
                beta = A*a1-B*b1; gamma = A*a2-B*b2
                if beta == 0 or gamma == 0 or (beta > 0) == (gamma > 0): continue
                sol = line_solve(beta, gamma, h+A-B)
                if not sol: continue
                fs = make_forms(a1, a2, b1, b2, *sol)
                if admissible(fs):
                    res.append((max(c for c, d in fs), a1, a2, b1, b2, fs))
    res.sort(key=lambda r: (r[0], r[1]))
    return res[:limit]

def scan(forms, tmax, tlimit, nhits=1, want_cert=True):
    t_lo = max(0, max(-(-(5001-d)//c) for c, d in forms))
    out = []
    t0 = time.time()
    CH = 1 << 20
    start = t_lo
    while start <= tmax and time.time()-t0 < tlimit and len(out) < nhits:
        L = min(CH, tmax-start+1)
        ok = np.ones(L, dtype=bool)
        for (c, d) in forms:
            for p in SIEVE_P:
                if c % p == 0: continue
                r = (-d*pow(c, -1, p)) % p
                ok[(r-start) % p::p] = False
        for i in np.nonzero(ok)[0]:
            t = int(i)+start
            vals = [c*t+d for c, d in forms]
            if all(fmpz(v).is_probable_prime() for v in vals):
                if all(fmpz(v).is_prime() for v in vals):
                    out.append(t)
                    if len(out) >= nhits: break
            if time.time()-t0 > tlimit: break
        start += L
    return out, time.time()-t0

def verify(A, B, h, k, forms, t):
    """independent exact verification; returns n"""
    P1, P2, Q1, Q2 = [c*t+d for c, d in forms]
    assert len({P1, P2, Q1, Q2}) == 4
    for p in (P1, P2, Q1, Q2):
        assert fmpz(p).is_prime()
        assert gcd(p, A*B) == 1
    n = A*P1*P2; N = B*Q1*Q2
    assert N == n+h
    sn = sigma(A)*(P1+1)*(P2+1); sN = sigma(B)*(Q1+1)*(Q2+1)
    assert sN == k*sn
    return n

def solve_pair(A, B, h, k, tmax=3_000_000, tlimit=120, bmax=12, ntry=6):
    cands = candidate_forms(A, B, h, bmax)
    for (size, a1, a2, b1, b2, fs) in cands[:ntry]:
        hits, el = scan(fs, tmax, tlimit)
        if hits:
            n = verify(A, B, h, k, fs, hits[0])
            return dict(h=h, k=k, A=A, B=B, tup=[a1, a2, b1, b2], forms=fs, t=hits[0], n=n, size=size)
    return None
