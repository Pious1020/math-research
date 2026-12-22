"""Exact profile data for the 48 viable mod-11 profiles S (degree 12, p = 11).

Normalization (see README.md, Section 1):
  G(x) = f_12(x) = sum_{i=0}^{12} C(12,i) a_i x^(12-i),  a_0 = 1, a_1 = -1, a_11 = a_12 = 0,
  f_m(x) = sum_{i=0}^{m} C(m,i) a_i x^(m-i)   (normalized Hasse derivative, f_m ~ D^(12-m) G).
  S = {m in 2..10 : f_m(1) = 0},  T = {2..10} \\ S  (there a_m is 11-adically small).
  zeta_k = (1/11) sum_{j<=k} C(12,j) a_j  (k >= 1),  g(x) = G(x)/(x^2 (x-1)) = x^9 + 11 sum_k zeta_k x^(9-k).
  G(1) = 0  <=>  zeta_10 = 0  <=>  Lambda(t) = delta_S  (exact linear equation in t_m = a_m, m in T).
"""
from fractions import Fraction as Fr
from itertools import combinations
from math import comb
import json, sys
from pathlib import Path

P = 11
ROOT = Path(__file__).resolve().parent


def v11(q):
    q = Fr(q)
    if q == 0:
        return 10**9
    n, d, v = q.numerator, q.denominator, 0
    while n % P == 0:
        n //= P; v += 1
    while d % P == 0:
        d //= P; v -= 1
    return v


def red(q):
    """Reduction mod 11 of an 11-integral rational."""
    q = Fr(q)
    assert v11(q) >= 0, q
    return q.numerator * pow(q.denominator, -1, P) % P


def base_coefficients(S):
    """a^(S): exact rationals (integers) with a_m = 0 for m in T and f_m(1) = 0 for m in S."""
    a = [Fr(1), Fr(-1)]
    for m in range(2, 11):
        a.append(-sum(comb(m, j) * a[j] for j in range(m)) if m in S else Fr(0))
    return a + [Fr(0), Fr(0)]


def linear_coefficients(S):
    """a_i as affine functions of the free variables t_m (m in T): dict var->coef, key None = const."""
    T = [m for m in range(2, 11) if m not in S]
    a = [{None: Fr(1)}, {None: Fr(-1)}]
    for m in range(2, 11):
        if m in S:
            d = {}
            for j in range(m):
                for k, c in a[j].items():
                    d[k] = d.get(k, 0) - comb(m, j) * c
            a.append({k: c for k, c in d.items() if c != 0})
        else:
            a.append({m: Fr(1)})
    return T, a


def profile_data(S):
    S = tuple(S)
    T, a = linear_coefficients(S)
    beta = [Fr(comb(12, k), 11) for k in range(13)]
    # zeta_10 = -1 + sum_{k=2}^{10} beta_k a_k  (exact affine function of t)
    z10 = {None: Fr(-1)}
    for k in range(2, 11):
        for key, c in a[k].items():
            z10[key] = z10.get(key, 0) + beta[k] * c
    const = z10.pop(None)
    lam = {m: z10.get(m, Fr(0)) for m in T}  # Lambda(t) = sum lam_m t_m
    delta = -const                              # Lambda(t) = delta_S
    ab = base_coefficients(S)
    abar = [red(x) for x in ab[:11]]
    zbar = []
    z = Fr(-1)
    for k in range(1, 10):
        if k >= 2:
            z += beta[k] * ab[k]
        zbar.append(red(z))
    kstar = max(k for k in range(1, 10) if zbar[k - 1] != 0)
    info = {}
    for m in T:
        im = max(i for i in range(m) if abar[i] != 0)
        info[m] = dict(i=im, d=m - im, lam=str(lam[m]), lambar=red(lam[m]),
                       c=red(lam[m]) * comb(m, im) * abar[im] % P)
    return dict(S=S, T=T, abar=abar, zbar=zbar, kstar=kstar, delta=str(delta),
                v_delta=v11(delta), N=str(-delta * 12 / 11), info=info)


def profiles():
    def cond(S):
        return sum(comb(12, i) * x for i, x in enumerate(base_coefficients(S)))
    out = []
    for r in range(10):
        for S in combinations(range(2, 11), r):
            if cond(S) % 121 == 0:
                out.append(S)
    return out


if __name__ == '__main__':
    allS = profiles()
    assert len(allS) == 48
    rows = [profile_data(S) for S in allS]
    for r in rows:
        S = r['S']
        caseA = r['abar'][10] != 0
        print(S, 'A' if caseA else 'B', 'k*=%d' % r['kstar'], 'vdelta=%d' % r['v_delta'], 'N=', r['N'],
              ' '.join('%d:d%d,c%d' % (m, x['d'], x['c']) for m, x in r['info'].items()))
    (ROOT / 'profiles_data.json').write_text(json.dumps(rows, indent=1) + '\n')
