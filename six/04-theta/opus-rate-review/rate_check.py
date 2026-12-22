#!/usr/bin/env python3
"""Numerical sanity check of the tau-dependence in (8), (9), (10).

phi(x) = sqrt(x^2 + 4 tau); sigma solves E phi(sigma g) = 2 sqrt(1+tau).
Offspring law: P(X=0)=4/sigma^2, P(X=j)=beta_j^2/sigma^2.  Factorial moments
E(X)_b = sigma^{2b-2} E|phi^{(b)}(sigma g)|^2 (Hermite derivative identity).
Galton-Watson progeny moments E B^r (r=1,2,3) from the exact recursions.
Claims tested: 1-EX >= c sqrt(tau); E(X)_b <= C tau^{1-b}; E B^r <= C tau^{-(2r-3/2)}.
Reports log-log slopes as tau -> 0; claimed exponents are upper bounds.
"""
import math
import numpy as np
from scipy import integrate, optimize

def gauss_E(f):
    # E f(g) for standard normal g; split at 0 and small scales for the kink
    dens = lambda x: math.exp(-x * x / 2) / math.sqrt(2 * math.pi)
    pts = [0.0, 1e-6, 1e-4, 1e-3, 1e-2, 0.1, 1.0, 4.0, 12.0]
    tot = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        tot += integrate.quad(lambda x: f(x) * dens(x), a, b, limit=200, epsabs=0, epsrel=1e-12)[0]
    return 2 * tot  # all integrands even

def moments(tau):
    phi = lambda x: math.sqrt(x * x + 4 * tau)
    sig = optimize.brentq(lambda s: gauss_E(lambda g: phi(s * g)) - 2 * math.sqrt(1 + tau), 1.0, 3.0, xtol=1e-14)
    d1 = lambda x: x / math.sqrt(x * x + 4 * tau)
    d2 = lambda x: 4 * tau / (x * x + 4 * tau) ** 1.5
    d3 = lambda x: -12 * tau * x / (x * x + 4 * tau) ** 2.5
    ders = [d1, d2, d3]
    fm = [sig ** (2 * b - 2) * gauss_E(lambda g, f=ders[b - 1]: f(sig * g) ** 2) for b in (1, 2, 3)]
    m1, m2, m3 = fm
    oneminus = gauss_E(lambda g: 4 * tau / (sig * sig * g * g + 4 * tau))
    EB1 = 1 / oneminus
    EB2 = (1 + 2 * m1 * EB1 + m2 * EB1 ** 2) / oneminus
    EB3 = (1 + 3 * m1 * EB1 + 3 * (m1 * EB2 + m2 * EB1 ** 2) + 3 * m2 * EB1 * EB2 + m3 * EB1 ** 3) / oneminus
    return sig, oneminus, m1, m2, m3, EB1, EB2, EB3

taus = [10.0 ** (-k / 2) for k in range(2, 13)]
rows = [moments(t) for t in taus]
print(" tau        sigma^2   1-EX      E(X)_2     E(X)_3     EB        EB^2       EB^3")
for t, r in zip(taus, rows):
    sig, om, m1, m2, m3, b1, b2, b3 = r
    print(f"{t:9.2e} {sig*sig:8.5f} {om:9.3e} {m2:10.3e} {m3:10.3e} {b1:9.3e} {b2:10.3e} {b3:10.3e}")
lt = np.log(taus)
def slope(y):
    return np.polyfit(lt[-5:], np.log(y)[-5:], 1)[0]
cols = list(zip(*rows))
print("\nfitted exponents of tau over the 5 smallest tau (claimed bound in brackets):")
print(f"  1-EX   : {slope(cols[1]):+.3f}  [>= +0.5 lower bound c sqrt(tau)]")
print(f"  E(X)_2 : {slope(cols[3]):+.3f}  [claimed upper bound tau^-1]")
print(f"  E(X)_3 : {slope(cols[4]):+.3f}  [claimed upper bound tau^-2]")
for r, i in ((1, 5), (2, 6), (3, 7)):
    print(f"  E B^{r}  : {slope(cols[i]):+.3f}  [claimed upper bound tau^-{2*r-1.5}]")
# ratio test: EB^r * tau^(2r-3/2) must stay bounded
for r, i in ((1, 5), (2, 6), (3, 7)):
    rat = [c * t ** (2 * r - 1.5) for c, t in zip(cols[i], taus)]
    print(f"  max_tau E B^{r} tau^({2*r-1.5}) = {max(rat):.3f}, at smallest tau {rat[-1]:.3e}")
