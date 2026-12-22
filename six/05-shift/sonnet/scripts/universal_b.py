#!/usr/bin/env python3
"""
Universal one-parameter-c four-prime identity (A=1, B k-perfect, i.e. sigma(B)=kB), any h, any integer c>=2:
   n   = (B c u - 1)(w - 1),        n+h = B (u-1)(c w - 1),
   B(c-1) u - (B c - 1) w = h + 1 - B.
 (a1,a2,b1,b2)=(Bc,1,1,c), A=1.  sigma(n)=B c u w ; sigma(n+h)=sigma(B) u c w = k B c u w.   [exact polynomial identity check below]
For every (B,h) with gcd(h,B)=1 we look for c in [2,CMAX] making the four linear forms Dickson-admissible.
(gcd(h,B)=1 is NECESSARY when A=1: n=P1P2 is coprime to B and B | n+h.)
usage: universal_b.py HMAX CMAX
"""
import sys
sys.path.insert(0, 'scripts')
from math import gcd
from sympy import divisor_sigma, symbols, expand
import tuples as T

H = int(sys.argv[1]); CMAX = int(sys.argv[2])
# k-perfect numbers: first few of each index from OEIS lists / pairs file / known perfect numbers
import re
def load(f):
    txt = open(f).read()
    return [int(x) for x in re.findall(r'\d{6,}', ' '.join(l.split(' ', 2)[2] for l in txt.splitlines() if l.startswith(('%S','%T','%U'))))]
Bs = {2: [6, 28, 496, 8128, 33550336, 8589869056, 137438691328, 2305843008139952128],
      5: load('dl/oeis/A046060.txt')[:8], 6: load('dl/oeis/A046061.txt')[:6]}
for K in (3, 4):
    Bs[K] = []
    for line in open('out/pairs_A2e4_B1e9.txt'):
        A, B, k = map(int, line.split())
        if A == 1 and k == K: Bs[K].append(B)
    Bs[K] = sorted(set(Bs[K]))[:8]
# exact polynomial identity check (symbolic in B,c,u,w -> via line param) for a sample
u, w, Bs_, c, h = symbols('u w B c h')
n = (Bs_*c*u - 1)*(w - 1); N = Bs_*(u - 1)*(c*w - 1)
d = expand(N - n)
assert d == expand(Bs_*(c-1)*u - (Bs_*c - 1)*w + Bs_ - 1), d     # exact polynomial identity
print("identity (symbolic, exact): N - n = B(c-1)u - (Bc-1)w + (B-1);  N-n=h <=> B(c-1)u-(Bc-1)w = h+1-B")
tot = fail = 0
mincs = {}
for K, L in Bs.items():
    for B in L:
        if int(divisor_sigma(B)) != K*B: continue
        res_fail = []
        for hh in range(1, H+1):
            if gcd(hh, B) != 1: continue
            tot += 1
            found = None
            for cc in range(2, CMAX+1):
                A, a1, a2, b1, b2 = 1, B*cc, 1, 1, cc
                beta = A*a1 - B*b1; gamma = A*a2 - B*b2; delta = hh + A - B
                sol = T.line_solve(beta, gamma, delta)
                if not sol: continue
                u0, w0, m, n_, g = sol
                fs = T.forms((A,B,a1,a2,b1,b2), u0, w0, m, n_)
                if T.admissible(fs):
                    found = cc; break
            if found is None: res_fail.append(hh)
            else: mincs[(K,B,hh)] = found
        fail += len(res_fail)
        print("k=%d B=%d (rad has %d primes): h<=%d coprime to B: %d tested, no admissible c<=%d for h in %s" %
              (K, B, len(T.factorint(B)), H, sum(1 for x in range(1, H+1) if gcd(x, B) == 1), CMAX, res_fail[:20]), flush=True)
print("TOTAL (B,h) tested: %d ; failures: %d ; max minimal c used: %d" % (tot, fail, max(mincs.values())))
