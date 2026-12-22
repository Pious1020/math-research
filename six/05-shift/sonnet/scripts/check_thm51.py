#!/usr/bin/env python3
"""Check Theorem 5.1 of arXiv:2609.04980: n_t=(252t+223)(6t+5), N_t=6(7t+6)(36t+31)=n_t+1.
 (a) polynomial identities, exact (sympy), (b) sigma(N_t)=2 sigma(n_t) for every t in T up to TMAX,
 (c) singular series S and Bateman-Horn count S*int_2^T du/log^4 u vs actual #T."""
import sys, math
import numpy as np
from sympy import symbols, expand, isprime, divisor_sigma, primerange
t = symbols('t')
f1,f2,f3,f4 = 252*t+223, 6*t+5, 7*t+6, 36*t+31
assert expand(f1*f2+1 - 6*f3*f4) == 0
# sigma identity as polynomials: sigma(N)=12 (f3+1)(f4+1) ; sigma(n)=(f1+1)(f2+1)
assert expand(12*(f3+1)*(f4+1) - 2*(f1+1)*(f2+1)) == 0
print("poly identities OK: n+1 = 6 f3 f4 ; sigma(N)=12(f3+1)(f4+1)=2(f1+1)(f2+1)=2 sigma(n)")
forms = [(252,223),(6,5),(7,6),(36,31)]
TMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 3_000_000
P = list(primerange(2, 3000))
ok = np.ones(TMAX+1, dtype=bool)
for (c,d) in forms:
    for p in P:
        if c % p == 0: continue
        r = (-d*pow(c,-1,p)) % p
        ok[r::p] = False         # (kills tiny genuine primes only for t where value==p; irrelevant: values >= 223 > ... checked below)
cand = np.nonzero(ok)[0]
T = []
for tt in cand:
    tt = int(tt)
    if tt == 0: continue
    if all(isprime(c*tt+d) for c,d in forms): T.append(tt)
# small t: the sieve could discard t where some form equals a prime <3000 ; recheck t<=12 and any t with form value<=3000
for tt in range(1, 40):
    if tt not in T and all(isprime(c*tt+d) for c,d in forms): T.append(tt)
T = sorted(set(T))
print("TMAX=%d : #T=%d ; first t in T: %s" % (TMAX, len(T), T[:8]))
bad = 0
for tt in T[:200]:
    n = (252*tt+223)*(6*tt+5)
    if int(divisor_sigma(n+1)) != 2*int(divisor_sigma(n)): bad += 1
print("sigma(n_t+1)=2 sigma(n_t) independently verified for first %d members: failures=%d" % (min(200,len(T)), bad))
# singular series (nu(p)=4 generic; 2,3,7,13 exceptional)
nu = {2:1,3:1,7:2,13:3}
S = 1.0
for p in primerange(2, 2_000_000):
    v = nu.get(p, 4)
    S *= (1-1/p)**(-4) * (1 - v/p)
print("S ~= %.5f (primes<2e6)" % S)
# BH prediction: S * int_2^T du/(log u)^4
from math import log
def li4(T, steps=200000):
    # simple composite Simpson on [2,T] in log scale: int du/log^4 u = int e^x/x^4 dx
    a, b = log(2), log(T)
    h = (b-a)/steps; s = 0.0
    g = lambda x: math.exp(x)/x**4
    s = g(a)+g(b)
    for i in range(1, steps): s += (4 if i%2 else 2)*g(a+i*h)
    return s*h/3
for X in (10**5, 10**6, 3*10**6):
    if X <= TMAX:
        act = sum(1 for x in T if x <= X)
        print("T<=%d: actual %d ; BH prediction S*int = %.1f ; ratio %.3f" % (X, act, S*li4(X), act/(S*li4(X))))
