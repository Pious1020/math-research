"""Classify every extremal (G,k) found by exhaustive_small.py (D_k(G) = f(n-2), G nonthreshold).

Test: G = G(H) (P4 gadget) with H threshold and k = c(H)+2, c = number of 'J' (dominating) steps
of the creation sequence of H.  Also: the set of (creation sequence, k) must be EXACTLY
{(s, c(s)+2): s in {I,J}^(n-5)}, i.e. 2^(n-5) isomorphism classes, C(n-5,k-2) of them at each k.
usage: python3 classify_extremal.py n
"""
import json
import sys
from itertools import combinations, product
from math import comb
import numpy as np


def adjacency(n, mask):
    A = np.zeros((n, n), dtype=np.int64)
    for i, (a, b) in enumerate(combinations(range(n), 2)):
        if mask >> i & 1:
            A[a, b] = A[b, a] = 1
    return A


def creation_sequence(H):
    """Peel isolated/dominating vertices; return string over I/J (length h-1) or None if not threshold."""
    idx = list(range(len(H)))
    out = []
    while len(idx) > 1:
        sub = H[np.ix_(idx, idx)]
        d = sub.sum(1)
        iso = np.flatnonzero(d == 0)
        dom = np.flatnonzero(d == len(idx) - 1)
        if len(iso):
            out.append('I')
            idx.pop(int(iso[0]))
        elif len(dom):
            out.append('J')
            idx.pop(int(dom[0]))
        else:
            return None
    return ''.join(reversed(out))


def decompose(A):
    """Return (H, seq) if A is a P4-gadget graph G(H), else None."""
    n = len(A)
    deg = A.sum(1)
    tops = [v for v in range(n) if deg[v] == n - 2]
    leaves = [v for v in range(n) if deg[v] == 1]
    if len(tops) != 2 or len(leaves) != 2:
        return None
    u, v = tops
    if A[u, v] != 1:
        return None
    nb = {l: int(np.flatnonzero(A[l])[0]) for l in leaves}
    if set(nb.values()) != {u, v}:
        return None
    rest = [x for x in range(n) if x not in (u, v, *leaves)]
    if not all(A[u, x] and A[v, x] for x in rest):
        return None
    if any(A[l, x] for l in leaves for x in rest):
        return None
    H = A[np.ix_(rest, rest)]
    return H, creation_sequence(H)


if __name__ == '__main__':
    n = int(sys.argv[1])
    r = json.load(open(f'extremal_n{n}.json'))
    h = n - 4
    found = set()
    labeled = 0
    for mask, k, D in r['extremal']:
        A = adjacency(n, mask)
        res = decompose(A)
        assert res is not None, ("NOT a gadget graph", n, hex(mask), k)
        H, seq = res
        assert seq is not None, ("H not threshold", n, hex(mask), k)
        c = seq.count('J')
        assert k == c + 2, ("k != c+2", n, hex(mask), k, seq)
        found.add((seq, k))
        labeled += 1
    predicted = {(''.join(s), ''.join(s).count('J') + 2) for s in product('IJ', repeat=h - 1)}
    assert found == predicted, (sorted(predicted - found), sorted(found - predicted))
    per_k = {k: sum(1 for (_, kk) in found if kk == k) for k in range(2, n - 2)}
    assert all(per_k[k] == comb(n - 5, k - 2) for k in per_k)
    print(f"n={n}: min positive deficit over ALL graphs = f(n-2): {r['min_equals_f']}; "
          f"{labeled} extremal labeled (G,k); all are G(H), H threshold, k=c(H)+2; "
          f"{len(found)} classes = 2^(n-5) = {2 ** (n - 5)}; per k {per_k} = C(n-5,k-2); "
          f"next positive level {r['next_positive_above_f']:.6g}")
