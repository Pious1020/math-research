import itertools
import numpy as np
from certify_2k2_c5 import c_coeffs, bound_for_weights, optimize_cert

def check_integer_weights_2K2():
    A_2K2 = np.zeros((4, 4))
    A_2K2[0,1] = A_2K2[1,0] = A_2K2[2,3] = A_2K2[3,2] = 1
    orbits = [("orbit1 (0,1,2,3)", (0,1,2,3)), ("orbit2 (0,2,1,3)", (0,2,1,3)), ("orbit3 (0,2,3,1)", (0,2,3,1))]
    for name, order in orbits:
        pairs, consts, mats = c_coeffs(A_2K2, order)
        best = 0.0
        best_w = None
        for w in itertools.product(range(4), repeat=6):
            if sum(w) == 0:
                continue
            b = bound_for_weights(consts, mats, order, np.array(w, dtype=float), np.zeros(3))
            if b > best:
                best = b
                best_w = w
        print(f"2K2 {name}: best integer(0..3) bound = {best:.8f}, w = {best_w}")

def check_C5_orbits():
    A_C5 = np.zeros((5, 5))
    for i in range(5):
        j = (i + 1) % 5
        A_C5[i, j] = A_C5[j, i] = 1
    # Canonicalize permutations up to dihedral D5 (10 elements)
    auts = []
    for shift in range(5):
        auts.append(tuple((i + shift) % 5 for i in range(5)))
        auts.append(tuple((shift - i) % 5 for i in range(5)))
    seen = set()
    orbits = []
    for perm in itertools.permutations(range(5)):
        # perm[r] = vertex at rank r
        # apply aut g: vertex v -> g[v], so new perm is tuple(g[v] for v in perm)
        canon = min(tuple(g[v] for v in perm) for g in auts)
        if canon not in seen:
            seen.add(canon)
            orbits.append(canon)
    print(f"Number of C5 orbits: {len(orbits)}")
    worst_b = float("inf")
    for idx, order in enumerate(orbits):
        p, b, w, mus = optimize_cert(A_C5, order)
        worst_b = min(worst_b, b)
        print(f"  C5 orbit {idx} {order}: primal={p:.6f}, dual={b:.6f}")
    print(f"Worst C5 dual bound across all orbits: {worst_b:.8f}")

if __name__ == "__main__":
    check_integer_weights_2K2()
    check_C5_orbits()
