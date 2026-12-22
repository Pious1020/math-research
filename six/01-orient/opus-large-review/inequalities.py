"""Independent exact check of every numeric inequality used in sections 3-6 of ../proof.md.

Exponents with base < 1 are rounded DOWN to integers (valid upper bound for the failure terms).
Checks every integer n in [512, NMAX] directly (no monotonicity argument needed there),
and reports the least n from which each inequality holds on the whole scanned range.
"""
from fractions import Fraction as F
import math, sys

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 4000

def fl(x):  # floor of a Fraction
    return x.numerator // x.denominator

def checks(n):
    A = F(3 * n, 20) - 2
    out = {}
    out['A>0, 4n/A<28 (poor endpoints <=27)'] = A > 0 and F(4 * n) / A < 28
    out['2n/A<14 (matching loss)'] = A > 0 and F(2 * n) / A < 14
    out['(5n/2)/A<18 (sec4 endpoints<=17)'] = A > 0 and F(5 * n, 2) / A < 18
    # (2) with exponents floored
    e1 = fl(F(n, 10) - 2)
    e2 = fl(F(3 * n, 20) - 18)
    t1 = n * n * F(3, 4) ** max(e1, 0)
    t2 = 28 * 27 * F(7, 8) ** max(e2, 0)
    out['(2) union bound <1'] = e1 >= 0 and e2 >= 0 and t1 + t2 < 1
    # sec 4: two disjoint poor pairs, t<=18
    out['9n/5-10 > n+18-6'] = F(9 * n, 5) - 10 > n + 12
    # sec 4: pairs sharing vertex: 21n/20-6 > n+t-6 for t<=18
    out['21n/20-6 > n+12'] = F(21 * n, 20) - 6 > n + 12
    # sec 4: d >= n/4-1 > n/10+1 so d-1-n/10 > 0 (count meaningful)
    out['n/4-1-1-n/10>0'] = F(n, 4) - 2 - F(n, 10) > 0
    # sec 5
    e5 = fl(F(n, 2) - 2)
    out['sec5 n^2 (3/4)^(n/2-2)<1'] = n * n * F(3, 4) ** e5 < 1
    # sec 6 b>=3
    e6 = fl(F(n, 4) - 3)
    out['sec6 n^2 (5/6)^(n/4-3)<1'] = e6 > 0 and n * n * F(5, 6) ** e6 < 1
    # sec 6: n+2-3b > n/4 when b < n/4-1  <=> worst b = ceil(n/4-1)-1 ... check worst integer b
    bmax = math.ceil(F(n, 4) - 1) - 1  # largest integer b with b < n/4 - 1
    out['sec6 n+2-3b>n/4 (worst b)'] = n + 2 - 3 * bmax > F(n, 4)
    # sec 6 b=2 tournament: |W|^2 (3/4)^(|W|-2) < 1, |W| = n-4
    W = n - 4
    out['sec6 b=2 tournament'] = W * W * F(3, 4) ** (W - 2) < 1
    # sec 4 low vertices: n+1 > 3n/4
    out['n+1 > 3n/4'] = n + 1 > F(3 * n, 4)
    return out, (t1, t2)

first_ok = {}
bad = []
for n in range(13, NMAX + 1):
    res, _ = checks(n)
    for k, v in res.items():
        if not v:
            first_ok[k] = n + 1  # last failure so far
            if n >= 512:
                bad.append((n, k))
print('scanned n=13..%d' % NMAX)
print('failures at n>=512:', bad[:10] if bad else 'none')
res, (t1, t2) = checks(512)
print('at n=512: term1 < %.4f, term2 < %.4f, sum < %.4f' % (float(t1) + 1e-4, float(t2) + 1e-4, float(t1 + t2) + 1e-4))
print('least n0 such that inequality holds for all n0<=n<=NMAX:')
for k in res:
    print('  %-40s %s' % (k, first_ok.get(k, 13)))
# asymptotic monotonicity of the ratio-dependent quantities (real-valued)
for name, f in [('4n/A', lambda n: 4 * n / (3 * n / 20 - 2)), ('2n/A', lambda n: 2 * n / (3 * n / 20 - 2)),
                ('(5n/2)/A', lambda n: 2.5 * n / (3 * n / 20 - 2))]:
    vals = [f(n) for n in (512, 10**4, 10**6, 10**9)]
    print('  %s at 512,1e4,1e6,1e9: %s (limit %s)' % (name, ['%.3f' % v for v in vals], {'4n/A': '80/3', '2n/A': '40/3', '(5n/2)/A': '50/3'}[name]))
