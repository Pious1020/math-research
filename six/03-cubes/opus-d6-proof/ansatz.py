"""Layer LP for the diagonal measure on Z_{2^a} x Z_{3^b} with a period-2 ansatz in the 3-adic layer k.
Variables alpha[i][type], i = 2-adic layer (0..a, a = the zero 2-part), type in {H (k=0), E (1<=k<=b-2, k even),
O (k odd), T1 (k=b-1), T0 (k=b, i.e. 3-part zero)}; measure per element = c*alpha with c = 6/(2^a 3^b).
Constraint nu(y) <= c for every y, generated from actual b (both parities) and mapped to types."""
import sys, itertools
import numpy as np
from fractions import Fraction
from scipy.optimize import linprog
def lay(x, p, e):
    if x == 0: return e
    k = 0
    while x % p == 0: x //= p; k += 1
    return k
def types(a):
    return [(i, t) for i in range(a+1) for t in ('H', 'O', 'E', 'T1', 'T0')]
def ktype(k, b):
    if k == 0: return 'H'
    if k == b: return 'T0'
    if k == b-1: return 'T1'
    return 'O' if k % 2 else 'E'
def rows_for(a, b):
    A2, B3 = 2**a, 3**b; T = types(a); idx = {t: n for n, t in enumerate(T)}
    reps2 = sorted({x for x in range(A2)}, key=lambda x: lay(x, 2, a))
    R = set()
    # one representative per (2-layer, 3-layer)
    r2 = {lay(x, 2, a): x for x in range(A2)}; r3 = {lay(x, 3, b): x for x in range(B3)}
    for i, y2 in r2.items():
        for k, y3 in r3.items():
            row = [0]*len(T)
            for j in range(1, 6):
                for x2 in range(A2):
                    if (j*x2) % A2 != y2: continue
                    for x3 in range(B3):
                        if (j*x3) % B3 == y3:
                            row[idx[(lay(x2, 2, a), ktype(lay(x3, 3, b), b))]] += 1
            R.add(tuple(row))
    return R
def sizes(a, b):
    # number of elements in class (i,k)
    s2 = lambda i: (2**(a-1-i) if i < a else 1)
    s3 = lambda k: (2*3**(b-1-k) if k < b else 1)
    return s2, s3
def mass_coeffs(a, b, include_tail=True):
    T = types(a); s2, s3 = sizes(a, b); c = Fraction(6, 2**a * 3**b)
    co = [Fraction(0)]*len(T); idx = {t: n for n, t in enumerate(T)}
    for i in range(a+1):
        for k in range(b+1):
            t = ktype(k, b)
            if not include_tail and t in ('T1', 'T0'): continue
            co[idx[(i, t)]] += c * s2(i) * s3(k)
    return co
if __name__ == '__main__':
    a = int(sys.argv[1]); b0 = int(sys.argv[2])
    T = types(a)
    R = set()
    for b in (b0, b0+1, b0+2, b0+3): R |= rows_for(a, b)
    R = sorted(R)
    # maximise worst of mass(b0) and mass(b0+1) without tails (tails >= 0 only add)
    m0 = mass_coeffs(a, b0, False); m1 = mass_coeffs(a, b0+1, False)
    # variables alpha (len T) and z: maximise z s.t. z <= m0.alpha, z <= m1.alpha, rows.alpha <= 1
    nT = len(T)
    A = [list(r) + [0] for r in R] + [[-float(x) for x in m0] + [1], [-float(x) for x in m1] + [1]]
    bnd = [1]*len(R) + [0, 0]
    res = linprog([0]*nT + [-1], A_ub=A, b_ub=bnd, bounds=[(0, None)]*nT + [(None, None)], method='highs')
    print('a', a, 'b0', b0, 'worst mass (no tail)', -res.fun, 'n row types', len(R))
    for t, v in zip(T, res.x): print('  ', t, round(v, 6))
