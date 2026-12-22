"""Exhaustive search over ALL graphs on n vertices (up to isomorphism, via degree-sorted labelings),
every k=1..n-1, for positive deficits D_k <= f(n-2)+1e-6.

Why this is enough to find the closest nonthreshold graphs:
  * threshold graphs have integer Laplacian spectrum (Merris), hence integer D_k, so any D_k in (0,1)
    belongs to a NONthreshold graph (and f(n-2) < 1 for n>=5);
  * every isomorphism class has a labeling with non-increasing degrees, so filtering on that
    loses no class.
Outputs: min positive deficit over all graphs, list of extremal (mask,k,D) with |D-f|<1e-9,
and the next distinct positive deficit above f.
usage: python3 exhaustive_small.py n [chunk_log2]
"""
import json
import sys
import time
from itertools import combinations
import numpy as np
from gadget import f


def run(n, chunk=1 << 20):
    pairs = list(combinations(range(n), 2))
    E = len(pairs)
    iu = np.array([p[0] for p in pairs])
    ju = np.array([p[1] for p in pairs])
    inc = np.zeros((E, n), dtype=np.float32)
    inc[np.arange(E), iu] = 1
    inc[np.arange(E), ju] = 1
    fn = f(n - 2)
    shift = np.arange(E, dtype=np.int64)
    extremal = []
    min_pos = np.inf
    min_all = np.inf
    above = []
    survivors = 0
    t0 = time.time()
    for start in range(0, 1 << E, chunk):
        masks = np.arange(start, min(start + chunk, 1 << E), dtype=np.int64)
        bits = ((masks[:, None] >> shift) & 1).astype(np.float32)
        deg = bits @ inc
        ok = np.all(deg[:, :-1] >= deg[:, 1:], axis=1)
        masks, bits, deg = masks[ok], bits[ok], deg[ok]
        if not len(masks):
            continue
        survivors += len(masks)
        A = np.zeros((len(masks), n, n))
        A[:, iu, ju] = bits
        A[:, ju, iu] = bits
        L = -A
        L[:, np.arange(n), np.arange(n)] = deg
        w = np.linalg.eigvalsh(L)[:, ::-1]
        cs = np.cumsum(w, axis=1)
        m = deg.sum(1) / 2
        for k in range(1, n):
            D = m + k * (k + 1) / 2 - cs[:, k - 1]
            min_all = min(min_all, float(D.min()))
            pos = D > 1e-9
            if pos.any():
                min_pos = min(min_pos, float(D[pos].min()))
            near = pos & (np.abs(D - fn) < 1e-9)
            for j in np.flatnonzero(near):
                extremal.append((int(masks[j]), k, float(D[j])))
            up = pos & (D > fn + 1e-9) & (D < 1.0)
            if up.any():
                above.append(float(D[up].min()))
    dt = time.time() - t0
    nxt = min(above) if above else None
    assert min_all > -1e-9, ('Brouwer violated?', n, min_all)
    return dict(n=n, f=fn, survivors=survivors, min_deficit_all_k=min_all, min_positive_deficit=min_pos,
                min_equals_f=abs(min_pos - fn) < 1e-9, next_positive_above_f=nxt,
                n_extremal_labeled=len(extremal), extremal=extremal, seconds=round(dt, 1))


if __name__ == '__main__':
    n = int(sys.argv[1])
    chunk = 1 << (int(sys.argv[2]) if len(sys.argv) > 2 else 20)
    r = run(n, chunk)
    with open(f'extremal_n{n}.json', 'w') as fh:
        json.dump(r, fh)
    print({k: v for k, v in r.items() if k != 'extremal'})
