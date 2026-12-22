"""Theorem G (attachment calculus) and a census of small gadgets.

G = Q (+)_S H : disjoint union of Q (q vertices), H (h vertices), plus every edge between S (|S|=s)
and V(H).  Claim: spec L_G = { mu_i(H)+s : i=1..h-1 }  U  spec(M),
   M[a,b] = L_Q[a,b] + h*[a=b in S],   M[a,w] = -h*[a in S],   M[w,b] = -[b in S],   M[w,w] = s,
(a,b in V(Q), w = the H-block).  We use the symmetric version with off-diagonal -sqrt(h)[a in S].
Part 1: random check of the spectrum identity.
Part 2: random check of additivity  D_{s+j}(G) = Delta + D_j(H)  when separation holds.
Part 3: census, all cores Q on q<=5 vertices (labeled), all S, H = K_{j+1} U isolates (tight at j):
        smallest positive deficit D_k(G) over all (Q,S,h,j,k), per n = q+h; compare with f(n-2);
        every minimizer is rebuilt as an explicit graph and tested to be a P4-gadget graph.
"""
import sys
from itertools import combinations
from math import comb, sqrt
import numpy as np
from gadget import f, laplacian, spectrum, deficit_all, random_graph, clique_plus_isolates
from classify_extremal import decompose


def build(Q, S, H):
    q, h = len(Q), len(H)
    A = np.zeros((q + h, q + h), dtype=np.int64)
    A[:q, :q] = Q
    A[q:, q:] = H
    for a in S:
        A[a, q:] = 1
        A[q:, a] = 1
    return A


def quotient_sym(Q, S, h):
    q = len(Q)
    M = np.zeros((q + 1, q + 1))
    M[:q, :q] = laplacian(Q)
    for a in S:
        M[a, a] += h
        M[a, q] = M[q, a] = -sqrt(h)
    M[q, q] = len(S)
    return M


rng = np.random.default_rng(7)

# ------------------------------------------------ part 1 + 2: random verification
bad = 0
n1 = n2 = 0
worst = 0.0
for trial in range(1500):
    q = int(rng.integers(1, 7))
    h = int(rng.integers(2, 9))
    Q = random_graph(rng, q, rng.uniform(0.1, 0.9))
    S = [a for a in range(q) if rng.random() < 0.5]
    s = len(S)
    H = random_graph(rng, h, rng.uniform(0.1, 0.9))
    G = build(Q, S, H)
    muH = np.sort(spectrum(H))[::-1]
    pred = np.sort(np.concatenate([muH[: h - 1] + s, np.linalg.eigvalsh(quotient_sym(Q, S, h))]))[::-1]
    err = np.max(np.abs(pred - spectrum(G)))
    worst = max(worst, err)
    assert err < 1e-9, (trial, err)
    n1 += 1
    # additivity when the s top quotient eigenvalues separate from the H block
    th = np.sort(np.linalg.eigvalsh(quotient_sym(Q, S, h)))[::-1]
    if s >= 1 and th[s - 1] >= h + s - 1e-12 and (len(th) == s or th[s] <= s + 1e-12):
        m = int(G.sum()) // 2
        Delta = int(Q.sum()) // 2 + h * s + comb(s + 1, 2) - th[:s].sum()
        dG, dH = deficit_all(G), deficit_all(H)
        for j in range(0, h):
            e2 = abs(dG[s + j] - (Delta + dH[j]))
            worst = max(worst, e2)
            assert e2 < 1e-9, (trial, j, e2)
        n2 += 1
print(f"part 1: spectrum identity verified on {n1} random (Q,S,H), max err {worst:.2e}")
print(f"part 2: additivity verified on {n2} random instances satisfying the separation hypothesis")

# ------------------------------------------------ part 3: census of cores with q<=5
best = {}      # n -> (deficit, [(q,Qmask,Smask,h,j,k)])
for q in range(1, 6):
    pairs = list(combinations(range(q), 2))
    for qmask in range(1 << len(pairs)):
        Q = np.zeros((q, q), dtype=np.int64)
        for i, (a, b) in enumerate(pairs):
            if qmask >> i & 1:
                Q[a, b] = Q[b, a] = 1
        eQ = int(Q.sum()) // 2
        for smask in range(1 << q):
            S = [a for a in range(q) if smask >> a & 1]
            s = len(S)
            for h in range(1, 14 - q + 1):
                n = q + h
                if n < 5:
                    continue
                th = np.linalg.eigvalsh(quotient_sym(Q, S, h))
                for j in range(0, h):
                    spec = np.concatenate([th, np.full(j, j + 1 + s, dtype=float), np.full(h - 1 - j, float(s))])
                    spec = np.sort(spec)[::-1]
                    m = eQ + h * s + comb(j + 1, 2)   # e(H)=C(j+1,2)
                    cs = np.cumsum(spec)
                    for k in range(1, n):
                        d = m + comb(k + 1, 2) - cs[k - 1]
                        if d > 1e-9 and d < 0.999:     # (0,1): automatically nonthreshold (threshold deficits are integers)
                            cur = best.get(n)
                            if cur is None or d < cur[0] - 1e-9:
                                best[n] = (d, [(q, qmask, smask, h, j, k)])
                            elif abs(d - cur[0]) <= 1e-9:
                                cur[1].append((q, qmask, smask, h, j, k))
print("part 3: census, cores Q with q<=5 vertices, all S, H=K_(j+1) U isolates (tight at j)")
for n in sorted(best):
    d, lst = best[n]
    ok = 0
    for (q, qmask, smask, h, j, k) in lst:
        pairs = list(combinations(range(q), 2))
        Q = np.zeros((q, q), dtype=np.int64)
        for i, (a, b) in enumerate(pairs):
            if qmask >> i & 1:
                Q[a, b] = Q[b, a] = 1
        S = [a for a in range(q) if smask >> a & 1]
        G = build(Q, S, clique_plus_isolates(j, h))
        assert abs(deficit_all(G)[k] - d) < 1e-8
        res = decompose(G)
        ok += res is not None and res[1] is not None and k == res[1].count('J') + 2
    print(f"  n={n}: min positive deficit {d:.9f}  f(n-2)={f(n - 2):.9f}  equal={abs(d - f(n - 2)) < 1e-9}  "
          f"minimizers {len(lst)}, all rebuilt as G(H) threshold H: {ok == len(lst)}")
    assert abs(d - f(n - 2)) < 1e-9 and ok == len(lst)
sys.exit(0)
