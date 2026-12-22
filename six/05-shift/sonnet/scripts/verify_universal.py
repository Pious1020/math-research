#!/usr/bin/env python3
"""Explicit exact verification of the universal c-family (A=1, sigma(B)=kB):
   n=(Bcu-1)(w-1), n+h=B(u-1)(cw-1), B(c-1)u-(Bc-1)w=h+1-B.  Uses scan()/verify() from explicit.py."""
import sys
sys.path.insert(0, 'scripts')
import tuples as T, explicit as E
from sympy import divisor_sigma
cases = [(2,6,[1,5,7,11,13]), (2,28,[1,3,5,9,13,15]), (2,496,[1,3,7,9,21]), (3,120,[1,7,11,13,17]), (3,672,[1,5,11,13]),
         (4,30240,[1,11,13,17]), (4,32760,[1,17,19]), (5,14182439040,[1,13,23]), (6,154345556085770649600,[1,23])]
tot = bad = 0
for K, B, hs in cases:
    assert int(divisor_sigma(B)) == K*B
    for h in hs:
        for c in range(2, 80):
            A, a1, a2, b1, b2 = 1, B*c, 1, 1, c
            beta = A*a1 - B*b1; gamma = A*a2 - B*b2
            sol = T.line_solve(beta, gamma, h + A - B)
            if not sol: continue
            u0, w0, m, n_, g = sol
            fs = T.forms((A,B,a1,a2,b1,b2), u0, w0, m, n_)
            if not T.admissible(fs): continue
            hits, s_lo = E.scan(fs, 20_000_000 if K >= 5 else 3_000_000, 6)
            cell = dict(A=A,B=B,h=h,k=K,forms=fs)
            vs = [E.verify(cell, s) for s in hits]
            ok = [v for v in vs if v['primes_ok'] and v['identity'] and v['sigma_struct_ok'] and v['distinct'] and v['coprime'] and v['sigma_independent_ok'] is not False]
            tot += len(vs); bad += len(vs) - len(ok)
            print("k=%d B=%d h=%d c=%d : %d verified solutions; first n=%s" % (K, B, h, c, len(ok), (str(min(v['n'] for v in ok))[:60] if ok else '-')), flush=True)
            break
print("total hits %d, failures %d" % (tot, bad))
