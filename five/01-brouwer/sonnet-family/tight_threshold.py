"""Theorem C checks (threshold graphs): for threshold H on h vertices with c = #dominating steps,
   D_j(H) >= 0 for 0<=j<=h-1 with equality iff j = c = omega(H)-1,
and the one-vertex recursions
   (I) D_j(H + K_1) = D_j(H)            0<=j<=h
   (J) D_j(K_1 v H) = D_{j-1}(H)        1<=j<=h .
Also the census: over ALL graphs on h<=7 vertices, tight pairs (H,j), 0<=j<=h-1, occur only for
threshold H (and then only j=omega-1).
"""
import time
from itertools import combinations, product
import numpy as np
from gadget import deficit_all, threshold_from_sequence, is_threshold

# ---- all threshold graphs h<=12 -------------------------------------------------------------
checked = 0
for h in range(2, 13):
    for seq in product('IJ', repeat=h - 1):
        s = ''.join(seq)
        A = threshold_from_sequence(s)
        c = s.count('J')
        D = deficit_all(A)
        # integer valued (threshold spectra are integral)
        assert np.allclose(D, np.round(D), atol=1e-8), (s, D)
        for j in range(0, h):
            if j == c:
                assert abs(D[j]) < 1e-8, (s, j, D[j])
            else:
                assert D[j] > 0.5, (s, j, D[j])
        # clique number = c+1
        # (largest clique: brute force for small h only)
        if h <= 9:
            best = 1
            for r in range(2, h + 1):
                if any(all(A[a, b] for a, b in combinations(S, 2)) for S in combinations(range(h), r)):
                    best = r
            assert best == c + 1, (s, best, c)
        # recursion (I),(J) against previous graph
        prev = threshold_from_sequence(s[:-1])
        Dp = deficit_all(prev)
        if s[-1] == 'I':
            assert all(abs(D[j] - Dp[j]) < 1e-8 for j in range(0, h))
        else:
            assert all(abs(D[j] - Dp[j - 1]) < 1e-8 for j in range(1, h))
        checked += 1
print(f"threshold graphs h=2..12: {checked} creation sequences; D_j=0 iff j=c=omega-1; recursions I/J OK")

# ---- census over ALL graphs, h<=7 (degree-sorted labelings cover every isomorphism class) ---
for h in range(2, 8):
    pairs = list(combinations(range(h), 2))
    E = len(pairs)
    iu = np.array([p[0] for p in pairs]); ju = np.array([p[1] for p in pairs])
    inc = np.zeros((E, h), dtype=np.float32)
    inc[np.arange(E), iu] = 1; inc[np.arange(E), ju] = 1
    shift = np.arange(E, dtype=np.int64)
    tight_total = nonthr_tight = 0
    t0 = time.time()
    for start in range(0, 1 << E, 1 << 18):
        masks = np.arange(start, min(start + (1 << 18), 1 << E), dtype=np.int64)
        bits = ((masks[:, None] >> shift) & 1).astype(np.float32)
        deg = bits @ inc
        ok = np.all(deg[:, :-1] >= deg[:, 1:], axis=1)
        masks, bits, deg = masks[ok], bits[ok], deg[ok]
        A = np.zeros((len(masks), h, h)); A[:, iu, ju] = bits; A[:, ju, iu] = bits
        L = -A; L[:, np.arange(h), np.arange(h)] = deg
        w = np.linalg.eigvalsh(L)[:, ::-1]
        cs = np.cumsum(w, axis=1); m = deg.sum(1) / 2
        for j in range(0, h):          # 0 <= j <= h-1
            Dj = m + j * (j + 1) / 2 - (cs[:, j - 1] if j else 0.0)
            for idx in np.flatnonzero(np.abs(Dj) < 1e-9):
                tight_total += 1
                if not is_threshold(A[idx].astype(int)):
                    nonthr_tight += 1
    print(f"h={h}: tight (H,j) over all degree-sorted labeled graphs: {tight_total}; nonthreshold tight: {nonthr_tight}"
          f"  [{time.time() - t0:.1f}s]")
    assert nonthr_tight == 0
print("census: no nonthreshold graph on <=7 vertices is Brouwer-tight at any 0<=j<=h-1")
