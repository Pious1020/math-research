"""Check that every closest nonthreshold strict graph in ../certified.json (n=11..16)
is a P4-gadget graph G(H): two adjacent vertices u,v of degree n-2, each carrying its own
pendant vertex, everything else (the set H) adjacent to both u and v and to nothing else
outside H.  Then test Brouwer tightness of H at j=k-2 and the deficit identity
    def(G,k) = D(n) + def(H,k-2).
Reads certified.json only; writes nothing outside sonnet-family.
"""
import json
from itertools import combinations
from pathlib import Path
import numpy as np
from mpmath import mp, mpf, sqrt as msqrt, matrix, eigsy
from classify_extremal import creation_sequence

mp.dps = 60
HERE = Path(__file__).resolve().parent
data = json.loads((HERE.parent / 'certified.json').read_text())


def adjacency(n, code):
    mask = int(code, 16)
    A = np.zeros((n, n), dtype=np.int64)
    for i, (a, b) in enumerate(combinations(range(n), 2)):
        if mask >> i & 1:
            A[a, b] = A[b, a] = 1
    return A


def lap(A):
    return np.diag(A.sum(1)) - A


def spec_mp(A):
    """High precision Laplacian spectrum, descending."""
    n = len(A)
    L = matrix(n, n)
    for i in range(n):
        for j in range(n):
            L[i, j] = (int(A[i].sum()) if i == j else -int(A[i, j]))
    E = eigsy(L, eigvals_only=True)
    return sorted([E[i] for i in range(n)], reverse=True)


def D(n):
    N = mpf(n - 2)
    return N - (msqrt(N * N + 4) + msqrt(N * N - 4)) / 2


def deficit(A, k):
    sp = spec_mp(A)
    m = int(A.sum()) // 2
    return m + mpf(k * (k + 1)) / 2 - sum(sp[:k])


rows = []
for key in sorted(data, key=int):
    n = int(key)
    s = data[key]['strict']
    k, m = s['k'], s['m']
    A = adjacency(n, s['graph'])
    deg = A.sum(1)
    assert int(A.sum()) // 2 == m
    leaves = [v for v in range(n) if deg[v] == 1]
    tops = [v for v in range(n) if deg[v] == n - 2]
    assert len(leaves) == 2 and len(tops) == 2, (n, leaves, tops)
    u, v = tops
    l1, l2 = leaves
    # leaf attached to exactly one of u,v, cross-wise
    nb = {l: int(np.flatnonzero(A[l])[0]) for l in leaves}
    assert set(nb.values()) == {u, v}
    assert A[u, v] == 1
    rest = [x for x in range(n) if x not in (u, v, l1, l2)]
    assert all(A[u, x] == 1 and A[v, x] == 1 for x in rest)
    assert all(A[l, x] == 0 for l in leaves for x in rest)
    H = A[np.ix_(rest, rest)]
    h = len(rest)
    assert h == n - 4
    j = k - 2
    dH = deficit(H, j) if j >= 1 else mpf(int(H.sum()) // 2)
    dG = deficit(A, k)
    err = dG - D(n)
    tight = abs(dH) < mpf(10) ** -40
    # H structure
    degH = sorted(H.sum(1), reverse=True)
    print(f"n={n} k={k} j={j} h={h} eH={int(H.sum())//2}  def_G={mp.nstr(dG,12)}  D(n)={mp.nstr(D(n),12)}"
          f"  def_G-D={mp.nstr(err,3)}  def_H(j)={mp.nstr(dH,3)}  H tight={tight}")
    seq = creation_sequence(H)
    assert seq is not None and k == seq.count('J') + 2, (n, k, seq)
    print("    H degrees", [int(x) for x in degH], " creation sequence (first->last)", seq,
          " c(H)=", seq.count('J'), "k=c+2 OK")
    rows.append((n, k, tight, float(abs(err))))

assert all(r[2] for r in rows), "some H not tight"
assert all(r[3] < 1e-30 for r in rows), "deficit identity failed"
print("ALL SIX certified strict graphs are P4-gadget graphs G(H), H tight at j=k-2, deficit == D(n) to 1e-30")
