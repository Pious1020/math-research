"""Evaluate [d f0/dZ | f1] for 211134567 at s=1/4 on the 8 conjugate points over
F_11[a]/(a^8-3a^4-3) found by minAssGTZ (lex form in big.log); determinant by
full permutation expansion. Independent of verify.py's Laplace/reduce code."""
import json
from itertools import permutations
p = 11
g = [-3, 0, 0, 0, -3, 0, 0, 0, 1]  # a^8 - 3a^4 - 3, low degree first
N = 8
def norm(u):
    u = [c % p for c in u]
    for d in range(len(u) - 1, N - 1, -1):
        c = u[d]
        if c:
            for i in range(N + 1):
                u[d - N + i] = (u[d - N + i] - c * g[i]) % p
    u = (u + [0] * N)[:N]
    return u
def mul(u, v):
    r = [0] * (len(u) + len(v) - 1)
    for i, x in enumerate(u):
        if x:
            for j, y in enumerate(v):
                r[i + j] += x * y
    return norm(r)
def add(u, v): return [(x + y) % p for x, y in zip(u, v)]
def sc(c, u): return [(c * x) % p for x in u]
def const(c): return norm([c])
def apow(k): return norm([0] * k + [1])
a = apow(1); a5 = apow(5)
# coordinates x2..x7 from lex basis
pt = [sc(-4, a5), sc(-4, a5), add(sc(4, a5), sc(3, a)), sc(-5, a), add(sc(5, a5), sc(-2, a)), a]
def power(u, k):
    r = const(1)
    for _ in range(k): r = mul(r, u)
    return r
def evalpoly(f):
    s = const(0)
    for e, c in f:
        t = const(c)
        for x, k in zip(pt, e):
            if k: t = mul(t, power(x, k))
        s = add(s, t)
    return s
def deriv(f, i):
    out = []
    for e, c in f:
        if e[i]:
            e2 = list(e); e2[i] -= 1
            out.append((e2, c * e[i]))
    return out
d = json.load(open('big_forms.json'))
f0 = d['f0']; f1 = d['f1']
# sanity: point is a zero of every f0, and g irreducible-compatible check a^(11^8)=a
for f in f0: assert evalpoly(f) == const(0), 'point not on V(f0)'
x = a
for _ in range(8): x = power(x, 11)
assert x == a
for k in (1, 2, 4):
    y = a
    for _ in range(k): y = power(y, 11)
    assert y != a, k  # a not in a proper subfield: degree exactly 8
n = len(pt)
M = [[evalpoly(deriv(f, j)) for j in range(n)] + [evalpoly(h)] for f, h in zip(f0, f1)]
def sign(pm):
    s = 1; pm = list(pm)
    for i in range(len(pm)):
        while pm[i] != i:
            j = pm[i]; pm[i], pm[j] = pm[j], pm[i]; s = -s
    return s
D = const(0)
for pm in permutations(range(n + 1)):
    t = const(sign(pm))
    for r, cidx in enumerate(pm):
        t = mul(t, M[r][cidx])
        if t == const(0): break
    D = add(D, t)
print('det at point (coeffs of 1..a^7):', D, 'nonzero:', D != const(0))
# rank of the Jacobian block alone (is the residue point nonsingular for f0?)
print('f1 column at point:', [M[r][n] for r in range(n + 1)])
