#!/usr/bin/env python3
"""Lovasz theta of random Cayley graphs via the Fourier LP (exact LP, HiGHS).

Theta = max 1 + sum_c |c| x_c  s.t.  1 + sum_{c in N} x_c a_c(k) >= 0 for all characters k,
x_c = 0 on edge classes D.  a_c(k) = sum_{s in c} k(s) (real).

Groups: cyclic Z/n, elementary (Z/2)^m, mixed (Z/2)^a x Z/3.
Reports mean/std of log R and the paired effect of flipping one bit:
  mixed: the special class t0={(0,1),(0,2)} (= 2G minus 0) versus a generic 2-element class.
"""
import sys, math, numpy as np
from scipy.optimize import linprog

rng = np.random.default_rng(12345)

def theta(A, sizes, inN):
    # A: (num_chars, num_classes) matrix a_c(k); sizes: |c|; inN: bool mask of non-edge classes
    idx = np.flatnonzero(inN)
    M = A[:, idx]
    res = linprog(-sizes[idx], A_ub=-M, b_ub=np.ones(A.shape[0]), bounds=[(None, None)] * len(idx), method='highs')
    assert res.status == 0, res.message
    return 1 - res.fun

def walsh(m):
    H = np.array([[1.0]])
    for _ in range(m):
        H = np.block([[H, H], [H, -H]])
    return H

def mixed_group(a):
    E = 2 ** a
    W = walsh(a)  # W[u, x] = (-1)^{u.x}
    # classes: singletons (x,0), x != 0 (index x-1); pairs {(x,1),(x,2)} for all x (index E-1+x)
    rows = []
    for j in (0, 1):
        cj = 2.0 if j == 0 else -1.0
        rows.append(np.hstack([W[:, 1:], cj * W]))
    A = np.vstack(rows)  # characters (u, j) with j in {0,1} (j=2 duplicates j=1)
    sizes = np.hstack([np.ones(E - 1), 2 * np.ones(E)])
    special = E - 1 + 0       # class {(0,1),(0,2)}
    generic = E - 1 + 5       # class {(5,1),(5,2)}
    return A, sizes, 3 * E, special, generic

def cyclic_group(n):
    s = np.arange(1, n // 2 + 1)
    k = np.arange(0, n // 2 + 1)
    A = 2 * np.cos(2 * np.pi * np.outer(k, s) / n)
    sizes = 2 * np.ones(len(s))
    if n % 2 == 0:
        A[:, -1] /= 2
        sizes[-1] = 1
    return A, sizes, n, None, 0

def elem_group(m):
    W = walsh(m)
    return W[:, 1:], np.ones(2 ** m - 1), 2 ** m, None, 0

def run(name, grp, samples):
    A, sizes, n, special, generic = grp
    logs, dsp, dgen = [], [], []
    for _ in range(samples):
        inN = rng.random(A.shape[1]) < 0.5
        t = theta(A, sizes, inN)
        logs.append(math.log(t / math.sqrt(n)))
        for which, store in ((special, dsp), (generic, dgen)):
            if which is None:
                continue
            m1 = inN.copy(); m1[which] = True
            m0 = inN.copy(); m0[which] = False
            store.append(math.log(theta(A, sizes, m1) / theta(A, sizes, m0)))
    logs = np.array(logs)
    line = f"{name:>14} n={n:6d} L={math.log(n):5.2f}  mean logR={logs.mean():+.4f}  sd={logs.std(ddof=1):.4f}  mean|logR|={np.abs(logs).mean():.4f}"
    if dsp:
        line += f"  flip special: mean={np.mean(dsp):+.4f} sd={np.std(dsp, ddof=1):.4f}"
    if dgen:
        line += f"  flip generic: mean={np.mean(dgen):+.4f} sd={np.std(dgen, ddof=1):.4f}"
    print(line, flush=True)

if __name__ == '__main__':
    S = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    for a in (5, 7, 9):
        run(f"(Z2)^{a}xZ3", mixed_group(a), S)
    for n in (96, 384, 1536):
        run(f"Z/{n}", cyclic_group(n), S)
    for m in (7, 9, 11):
        run(f"(Z2)^{m}", elem_group(m), S)
