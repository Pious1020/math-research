#!/usr/bin/env python3
"""Check (8)-(10) of proof.md at higher order r (the proof needs arbitrary fixed r).

phi(x)=sqrt(x^2+4tau); sigma solves E phi(sigma g)=2 sqrt(1+tau).
E(X)_b = sigma^{2b-2} E|phi^{(b)}(sigma g)|^2  (Hermite derivative identity / sigma^2).
Claims: E(X)_b <= C tau^{3/2-b} (b>=2);  E B^r <= C_r tau^{-(3r/2-1)}.
E B^r from the exact recursion
 (1-EX) E B^r = sum_{(s,b) != (r,1)} C(r,s) E(X)_b/b! sum_{comp j of s into b parts} s!/prod j! prod E B^{j_i}.
"""
import math, itertools
import sympy as sp
from scipy import integrate, optimize

y = sp.symbols('y')
H = sp.sqrt(y**2 + 4)
RMAX = 6
hder = [sp.lambdify(y, sp.simplify(sp.diff(H, y, b)), 'math') for b in range(RMAX + 1)]

def E_gauss_even(f, scale):
    dens = lambda x: math.exp(-x * x / 2) / math.sqrt(2 * math.pi)
    pts = sorted(set([0.0] + [scale * m for m in (0.1, 0.3, 1, 3, 10, 30, 100, 300, 1000)] + [0.5, 1, 2, 4, 8, 14]))
    pts = [p for p in pts if p <= 14]
    tot = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        tot += integrate.quad(lambda x: f(x) * dens(x), a, b, limit=400, epsabs=0, epsrel=1e-11)[0]
    return 2 * tot

def data(tau):
    st = math.sqrt(tau)
    phi = lambda x: math.sqrt(x * x + 4 * tau)
    sig = optimize.brentq(lambda s: E_gauss_even(lambda g: phi(s * g), st / s) - 2 * math.sqrt(1 + tau), 1.5, 3.0, xtol=1e-14)
    fm = {}
    for b in range(1, RMAX + 1):
        # phi^{(b)}(x) = tau^{(1-b)/2} h^{(b)}(x/sqrt tau)
        f = lambda g, b=b: (tau ** ((1 - b) / 2) * hder[b](sig * g / st)) ** 2
        fm[b] = sig ** (2 * b - 2) * E_gauss_even(f, st / sig)
    one_minus = E_gauss_even(lambda g: 4 * tau / (sig * sig * g * g + 4 * tau), st / sig)
    EB = {0: 1.0}
    for r in range(1, RMAX + 1):
        tot = 1.0  # s = 0 term
        for s in range(1, r + 1):
            inner = 0.0
            for b in range(1, s + 1):
                if b == 1 and s == r:
                    continue
                cs = 0.0
                for comp in itertools.product(range(1, s + 1), repeat=b):
                    if sum(comp) != s:
                        continue
                    term = math.factorial(s)
                    for j in comp:
                        term /= math.factorial(j)
                        term *= EB[j]
                    cs += term
                inner += fm[b] / math.factorial(b) * cs
            tot += math.comb(r, s) * inner
        EB[r] = tot / one_minus
    return sig, one_minus, fm, EB

taus = [10.0 ** (-k / 2) for k in range(4, 13)]
rows = [(t,) + data(t) for t in taus]
print("tau      1-EX*tau^-1/2 " + " ".join(f"E(X)_{b}*tau^({b}-1.5)" for b in range(2, RMAX + 1)))
for t, sig, om, fm, EB in rows:
    print(f"{t:8.1e} {om / math.sqrt(t):10.4f}   " + " ".join(f"{fm[b] * t ** (b - 1.5):14.5f}" for b in range(2, RMAX + 1)))
print("\ntau      " + " ".join(f"EB^{r}*tau^({1.5*r-1:.1f})" for r in range(1, RMAX + 1)))
for t, sig, om, fm, EB in rows:
    print(f"{t:8.1e} " + " ".join(f"{EB[r] * t ** (1.5 * r - 1):14.5f}" for r in range(1, RMAX + 1)))
import numpy as np
lt = np.log(taus)
print("\nfitted log-log slopes over 5 smallest tau (claim: E(X)_b ~ tau^{3/2-b}, EB^r ~ tau^{-(3r/2-1)}):")
for b in range(2, RMAX + 1):
    sl = np.polyfit(lt[-5:], np.log([row[3][b] for row in rows])[-5:], 1)[0]
    print(f"  E(X)_{b}: {sl:+.4f}  vs {1.5 - b:+.1f}")
for r in range(1, RMAX + 1):
    sl = np.polyfit(lt[-5:], np.log([row[4][r] for row in rows])[-5:], 1)[0]
    print(f"  E B^{r}: {sl:+.4f}  vs {-(1.5 * r - 1):+.1f}")
