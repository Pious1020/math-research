#!/usr/bin/env python3
"""Exact Walsh check of the grafting identity (13) on small abelian groups.

For every sign pattern xi on the inversion classes we build the character-indexed
fields Z_T(k), apply K = F diag(eps) F^* / n, and take the exact Walsh
decomposition over all 2^{#classes} patterns.  Checked:
  W1  Z_bullet == sqrt(n) K e_0
  W2  top Walsh component of K U equals Z_{T*} for U = h_2(Z_.), h_4(Z_.),
      h_1(Z_.) h_1(Z_cherry), h_2(Z_.) h_2(Z_.)... (degree exactly 1+sum m d)
      and no component above that degree
  W3  E||KU - Z_{T*}||^2 == E||KU||^2 - E||Z_{T*}||^2 <= E||U||^2 - E||Z_{T*}||^2
Groups include antipodal singletons (Z/12, Z/4xZ/4), an elementary 2-group and
3-torsion (Z/3xZ/3xZ/... small).
"""
import itertools, math
import numpy as np

def group(ms):
    els = list(itertools.product(*[range(m) for m in ms]))
    idx = {e: i for i, e in enumerate(els)}
    add = lambda a, b: tuple((x + y) % m for x, y, m in zip(a, b, ms))
    neg = lambda a: tuple((-x) % m for x, m in zip(a, ms))
    n = len(els)
    # character table Fm[k, s] = conj(k(s))
    Fm = np.array([[np.exp(-2j * np.pi * sum(k[i] * s[i] / ms[i] for i in range(len(ms))))
                    for s in els] for k in els])
    cls, rep = {}, []
    for e in els[1:]:
        if e in cls: continue
        cls[e] = cls[neg(e)] = len(rep); rep.append(e)
    return els, idx, add, neg, n, Fm, cls

# trees as nested tuples; leaf = ()
LEAF = ()
CHERRY = (LEAF, LEAF)
STAR4 = (LEAF,) * 4
CL = tuple(sorted((CHERRY, LEAF)))

def nodes_of(t):
    out = []
    def rec(t, p):
        i = len(out); out.append((p, t))
        for c in t: rec(c, i)
    rec(t, -1)
    return out

def aut(t):
    a = 1
    from collections import Counter
    for c, m in Counter(t).items():
        a *= math.factorial(m) * aut(c) ** m
    return a

def field(t, G):
    """returns array Z[pattern, k] over all sign patterns, plus degree."""
    els, idx, add, neg, n, Fm, cls = G
    C = len(set(cls.values()))
    nd = nodes_of(t)
    leaves = [i for i, (p, tt) in enumerate(nd) if tt == ()]
    l, d = len(leaves), len(nd)
    acc = {}
    for lab in itertools.product(range(n), repeat=l):
        s = [None] * d
        for j, i in enumerate(leaves): s[i] = els[lab[j]]
        for i in reversed(range(d)):
            if s[i] is None:
                kids = [j for j, (p, _) in enumerate(nd) if p == i]
                v = s[kids[0]]
                for j in kids[1:]: v = add(v, s[j])
                s[i] = v
        if any(x == els[0] for x in s): continue
        cs = [cls[x] for x in s]
        if len(set(cs)) < d: continue
        mask = sum(1 << c for c in cs)
        key = (mask, idx[s[0]])
        acc[key] = acc.get(key, 0) + 1
    P = 1 << C
    pats = np.array([[1 - 2 * ((p >> c) & 1) for c in range(C)] for p in range(P)])
    Z = np.zeros((P, n), dtype=complex)
    for (mask, r), cnt in acc.items():
        chi = np.prod(pats[:, [c for c in range(C) if (mask >> c) & 1]], axis=1)
        Z += cnt * np.outer(chi, Fm[:, r])
    Z *= n ** (-l / 2) / math.sqrt(aut(t))
    return Z, d, pats

def _wht(X):
    H = X.copy(); P = H.shape[0]; h = 1
    while h < P:
        for i in range(0, P, 2 * h):
            a = H[i:i + h].copy(); b = H[i + h:i + 2 * h].copy()
            H[i:i + h] = a + b; H[i + h:i + 2 * h] = a - b
        h *= 2
    return H

def walsh_degree_parts(X, C):
    """X[pattern, k] -> dict degree -> component array (exact, via WHT)."""
    P = 1 << C
    H = _wht(X) / P  # coefficient of subset S at row S
    pc = np.array([bin(S).count('1') for S in range(P)])
    parts = {}
    for deg in sorted(set(pc)):
        Hd = H * (pc == deg)[:, None]
        if np.max(np.abs(Hd)) < 1e-13: continue
        parts[deg] = _wht(Hd)
    return parts

def hermite(m, z):
    # normalized probabilists' Hermite h_m = He_m / sqrt(m!)
    He = [np.ones_like(z), z]
    for j in range(1, m): He.append(z * He[j] - j * He[j - 1])
    return He[m] / math.sqrt(math.factorial(m))

def run(ms, tests):
    G = group(ms)
    els, idx, add, neg, n, Fm, cls = G
    C = len(set(cls.values()))
    P = 1 << C
    pats = np.array([[1 - 2 * ((p >> c) & 1) for c in range(C)] for p in range(P)])
    eps = np.zeros((P, n))
    for s, c in cls.items(): eps[:, idx[s]] = pats[:, c]
    def K(U):
        out = np.empty(U.shape, dtype=complex)
        for p in range(P):
            out[p] = Fm @ (eps[p] * (Fm.conj().T @ U[p])) / n
        return out
    Zdot, _, _ = field(LEAF, G)
    e0 = np.zeros((P, n)); e0[:, 0] = 1
    w1 = np.max(np.abs(Zdot - math.sqrt(n) * K(e0)))
    print(f"G=Z/{'xZ/'.join(map(str, ms))} n={n} classes={C}  W1 max|Z.-sqrt(n)Ke0|={w1:.1e}")
    cache = {LEAF: Zdot}
    for name, factors, tstar in tests:
        if len(nodes_of(tstar)) > C:
            print(f"   {name}: skipped (needs {len(nodes_of(tstar))} classes)"); continue
        U = np.ones((P, n), dtype=complex)
        for t, m in factors:
            if t not in cache: cache[t] = field(t, G)[0]
            U = U * hermite(m, cache[t])
        KU = K(U)
        Zs, dstar, _ = field(tstar, G)
        parts = walsh_degree_parts(KU, C)
        top = parts.get(dstar, np.zeros_like(KU))
        above = max([np.max(np.abs(v)) for dd, v in parts.items() if dd > dstar] + [0])
        e = lambda X: np.mean(np.sum(np.abs(X) ** 2, axis=1)) / n
        lhs = e(KU - Zs); mid = e(KU) - e(Zs); rhs = e(U) - e(Zs)
        print(f"   {name}: deg T*={dstar}  max|top-Z_T*|={np.max(np.abs(top - Zs)):.1e}  "
              f"above={above:.1e}  E||KU-Z||^2={lhs:.4f} = {mid:.4f} <= {rhs:.4f}  "
              f"E||Z_T*||_av^2={e(Zs):.3f}")

TESTS = [
    ("h2(Z.)->cherry", [(LEAF, 2)], CHERRY),
    ("h1(Z.)h1(Zch)->(ch,.)", [(LEAF, 1), (CHERRY, 1)], CL),
    ("h4(Z.)->star4", [(LEAF, 4)], STAR4),
]
if __name__ == '__main__':
    for ms in [(11,), (12,), (4, 4), (2, 2, 2, 2), (3, 3), (2, 6), (13,)]:
        run(ms, TESTS)
