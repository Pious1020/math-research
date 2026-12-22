#!/usr/bin/env python3
"""
For every covered (h,k) cell in out/fam_k*.json: scan the 4-prime family  s -> (P1,P2,Q1,Q2)
with a numpy small-prime sieve + sympy.isprime, then verify each hit EXACTLY:
   (i)   all four values prime (sympy.isprime: deterministic < 3.3e24, BPSW above),
   (ii)  n = A*P1*P2, N = n+h = B*Q1*Q2   (integer identity),
   (iii) sigma(N) == k*sigma(n) using sigma from the explicit factorisation,
   (iv)  if N < 1e24: sigma recomputed by sympy.factorint/divisor_sigma from scratch (independent).
usage: explicit.py SMAX TIME_PER_CELL out.json fam1.json fam2.json ...
"""
import sys, json, time
import numpy as np
from math import gcd
from sympy import isprime, factorint, divisor_sigma, primerange

SIEVE_P = list(primerange(2, 3000))

def sigma_from_factorization(fac):
    r = 1
    for p, e in fac.items():
        r *= (p**(e+1) - 1)//(p-1)
    return r

def scan(forms, smax, tlimit):
    # forms: list of (c,d); values c*s+d ; start s so that every form > 3000
    s_lo = max(0, max(-(-(3001 - d)//c) for c,d in forms))
    L = smax - s_lo + 1
    if L <= 0: return [], s_lo
    ok = np.ones(L, dtype=bool)
    for (c,d) in forms:
        for p in SIEVE_P:
            if c % p == 0:
                continue     # constant residue d mod p (nonzero by primitivity of the form mod p? checked below)
            r = (-d * pow(c, -1, p)) % p          # s = r mod p kills the form
            first = (r - s_lo) % p
            ok[first::p] = False
    # forms with p | c and p | d cannot occur (primitive); p | c, p !| d : no kill
    cand = np.nonzero(ok)[0]
    hits = []
    t0 = time.time()
    for idx in cand:
        s = int(idx) + s_lo
        vals = [c*s+d for c,d in forms]
        if all(isprime(v) for v in vals):
            hits.append(s)
            if len(hits) >= 6 or time.time()-t0 > tlimit: break
        if time.time()-t0 > tlimit: break
    return hits, s_lo

def verify(cell, s):
    A,B,h,k = cell['A'],cell['B'],cell['h'],cell['k']
    (c1,d1),(c2,d2),(c3,d3),(c4,d4) = cell['forms']
    P1,P2,Q1,Q2 = c1*s+d1, c2*s+d2, c3*s+d3, c4*s+d4
    ok = all(isprime(v) for v in (P1,P2,Q1,Q2))
    n = A*P1*P2; N = B*Q1*Q2
    ident = (N == n + h)
    distinct = len({P1,P2,Q1,Q2}) == 4
    cop = all(gcd(p, A*B) == 1 for p in (P1,P2,Q1,Q2))
    fA = factorint(A); fB = factorint(B)
    sn = sigma_from_factorization(fA) * (P1+1) * (P2+1)
    sN = sigma_from_factorization(fB) * (Q1+1) * (Q2+1)
    res = dict(s=s, n=n, N=N, P=[P1,P2], Q=[Q1,Q2], primes_ok=ok, identity=ident, distinct=distinct, coprime=cop,
               sigma_struct_ok=(sN == k*sn))
    if N < 10**24:
        res['sigma_independent_ok'] = (int(divisor_sigma(N)) == k*int(divisor_sigma(n)))
    else:
        res['sigma_independent_ok'] = None
    return res

def main():
    smax = int(sys.argv[1]); tcell = float(sys.argv[2]); outp = sys.argv[3]
    out = []
    t00 = time.time()
    for f in sys.argv[4:]:
        d = json.load(open(f))
        for h, cell in sorted(d['cells'].items(), key=lambda kv: int(kv[0])):
            if not cell: continue
            cell['forms'] = [tuple(x) for x in cell['forms']]
            hits, s_lo = scan(cell['forms'], smax, tcell)
            vers = [verify(cell, s) for s in hits]
            out.append(dict(k=cell['k'], h=cell['h'], A=cell['A'], B=cell['B'],
                            tuple=[cell['a1'],cell['a2'],cell['b1'],cell['b2']],
                            forms=cell['forms'], s_lo=s_lo, smax=smax, hits=vers))
            nv = sum(1 for v in vers if v['primes_ok'] and v['identity'] and v['sigma_struct_ok'])
            print("k=%d h=%d (A,B)=(%d,%d) size=%d : %d verified hits (first n=%s) [%.0fs]" %
                  (cell['k'], cell['h'], cell['A'], cell['B'], cell['size'], nv,
                   (str(vers[0]['n']) if vers else '-'), time.time()-t00), flush=True)
            json.dump(out, open(outp,'w'))
    json.dump(out, open(outp,'w'))

if __name__ == '__main__':
    main()
