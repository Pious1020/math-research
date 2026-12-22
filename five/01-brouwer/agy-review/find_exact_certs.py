import itertools
import numpy as np
from certify_2k2_c5 import c_coeffs, bound_for_weights

def search_2K2_orbit3():
    A_2K2 = np.zeros((4, 4))
    A_2K2[0,1] = A_2K2[1,0] = A_2K2[2,3] = A_2K2[3,2] = 1
    order = (0, 2, 3, 1)
    pairs, consts, mats = c_coeffs(A_2K2, order)
    # Try simple integer weights near [0.2228, 0.1502, 0.0938, 0.3626, 0.6787, 0.5717] * scale
    target = np.array([0.2228, 0.1502, 0.0938, 0.3626, 0.6787, 0.5717])
    best = 0.0
    best_w = None
    for scale in [4, 5, 6, 8, 9, 10]:
        w0 = np.round(target * scale).astype(int)
        for delta in itertools.product([-1, 0, 1], repeat=6):
            w = w0 + np.array(delta)
            if np.any(w < 0) or np.sum(w) == 0:
                continue
            b = bound_for_weights(consts, mats, order, w.astype(float), np.zeros(3))
            if b > best:
                best = b
                best_w = tuple(int(x) for x in w)
    print(f"2K2 orbit3 best small-int: {best:.10f}, w={best_w}")

def search_C5_all_orbits():
    A_C5 = np.zeros((5, 5))
    for i in range(5):
        j = (i + 1) % 5
        A_C5[i, j] = A_C5[j, i] = 1
    auts = []
    for shift in range(5):
        auts.append(tuple((i + shift) % 5 for i in range(5)))
        auts.append(tuple((shift - i) % 5 for i in range(5)))
    seen = set()
    orbits = []
    for perm in itertools.permutations(range(5)):
        canon = min(tuple(g[v] for v in perm) for g in auts)
        if canon not in seen:
            seen.add(canon)
            orbits.append(canon)
    # Test simple integer weights in {0, 1, 2}^10 (59049) or {0, 1}^10 (1023)
    # First test {0, 1}^10! There are only 1023 vectors!
    ws = [np.array(w, dtype=float) for w in itertools.product([0, 1], repeat=10) if sum(w) > 0]
    W_mat = np.array(ws)  # 1023 x 10
    worst_across = float("inf")
    for idx, order in enumerate(orbits):
        pairs, consts, mats = c_coeffs(A_C5, order)
        best = 0.0
        best_w = None
        for w in ws:
            b = bound_for_weights(consts, mats, order, w, np.zeros(4))
            if b > best:
                best = b
                best_w = tuple(int(x) for x in w)
        worst_across = min(worst_across, best)
        print(f"C5 orbit {idx} {order}: best 0/1-weight bound = {best:.8f}, w={best_w}")
    print(f"Worst C5 0/1-weight bound across all 12 orbits: {worst_across:.8f}")

if __name__ == "__main__":
    search_2K2_orbit3()
    search_C5_all_orbits()
