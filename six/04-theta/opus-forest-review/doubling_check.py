#!/usr/bin/env python3
"""Exact (all sign patterns) size of the low Walsh part of K h_2(Z_bullet).

For S = cherry (root with two leaf children), U_S[n] = h_2(Z_bullet) = (Z^2-1)/sqrt2.
The top (degree-3) Walsh part of K U_S[n] is Z_S (proof.md, Contraction).  The rest,
KU_S - Z_S, must be small for (14).  Heuristic prediction for the av-norm^2 of the rest:
eta(1-eta)/2 + O(1/n), eta=|G[2]|/n, coming from the doubling map s -> 2s.
"""
import itertools, math, sys
import numpy as np

def group(kind, p):
    if kind == 'cyclic':
        n = p
        els = [(s,) for s in range(n)]
        mods = (n,)
    elif kind == 'elem':
        els = list(itertools.product(range(2), repeat=p)); mods = (2,) * p
    elif kind == 'mixed':  # (Z/2)^p x Z/3
        els = list(itertools.product(*([range(2)] * p + [range(3)]))); mods = (2,) * p + (3,)
    return els, mods

def run(kind, p):
    els, mods = group(kind, p)
    n = len(els)
    idx = {e: i for i, e in enumerate(els)}
    neg = lambda e: tuple((-a) % m for a, m in zip(e, mods))
    zero = tuple(0 for _ in mods)
    classes, cls_of = [], {}
    for e in els:
        if e == zero or e in cls_of:
            continue
        c = len(classes); classes.append(e); cls_of[e] = c; cls_of[neg(e)] = c
    nc = len(classes)
    # character table chi[k, s] = exp(2 pi i sum k_j s_j / m_j)
    E = np.array(els)
    phase = sum(np.outer(E[:, j], E[:, j]) / mods[j] for j in range(len(mods)))
    chi = np.exp(2j * np.pi * phase)          # chi[k, s] = k(s)
    F = np.conj(chi)                          # F_{ks} = conj k(s)
    eta = sum(1 for e in els if all((2 * a) % m == 0 for a, m in zip(e, mods))) / n
    total_low = 0.0; total_KU = 0.0
    patterns = list(itertools.product((-1, 1), repeat=nc))
    # accumulate Walsh coefficients of degree 0 and 1 of KU (per character)
    deg0 = np.zeros(n); deg1 = np.zeros((nc, n)); sq = 0.0
    for pat in patterns:
        eps = np.zeros(n)
        for e in els:
            if e != zero:
                eps[idx[e]] = pat[cls_of[e]]
        Z = (F @ eps).real / math.sqrt(n)     # Z_bullet(k)
        U = (Z * Z - 1) / math.sqrt(2)
        KU = (F @ (eps * (chi.T @ U)) / n).real  # K = F diag(eps) F^*/n, F^* = chi^T (conj F transposed)
        sq += np.mean(KU ** 2)
        deg0 += KU
        pv = np.array(pat, dtype=float)
        deg1 += np.outer(pv, KU)
    N = len(patterns)
    deg0 /= N; deg1 /= N
    low = np.mean(deg0 ** 2) + np.sum(np.mean(deg1 ** 2, axis=1))
    print(f"{kind:6s} p={p}  n={n:3d}  classes={nc:2d}  eta={eta:.4f}  "
          f"E||KU||_av^2={sq / N:.5f}  low(deg<=1) part={low:.5f}  eta(1-eta)/2={eta * (1 - eta) / 2:.5f}", flush=True)

for kind, p in (('cyclic', 25), ('cyclic', 24), ('elem', 4), ('mixed', 2), ('mixed', 3)):
    run(kind, p)
