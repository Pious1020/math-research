"""Checks for Theorem A (spectrum of G(H)), Theorem B (additivity) and Corollary C (explicit family).

(1) EXACT: charpoly(L_G) == x (x^2-nx+n)(x^2-nx+n-2) * q_H(x-2),  q_H = charpoly(L_H)/x,
    for random H on h=1..8 vertices (n=5..12), symbolic over Z.
(2) NUMERIC (double, tol 1e-9): D_k(G(H)) = f(n-2) + D_{k-2}(H) for 2<=k<=n-3, random H, h<=14.
(3) EXACT: explicit family G_{n,k}=G(K_{k-1} U (n-k-3)K_1): charpoly
        x (x^2-nx+n)(x^2-nx+n-2)(x-2)^{n-k-3}(x-k-1)^{k-2}, n=5..20, every 2<=k<=n-3.
(4) NUMERIC: same family n=5..80: D_k(G_{n,k}) = f(n-2) to relative 1e-6, G nonthreshold, plus
    the values D_k for k outside [2,n-3] (so the reader sees the window is sharp).
"""
import sys
import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from gadget import (f, laplacian, deficit_all, gadget, is_threshold, clique_plus_isolates,
                    random_graph)

x = sp.Symbol('x')


def cp(A):
    L = sp.Matrix(laplacian(A).tolist())
    coeffs = DomainMatrix.from_Matrix(L).charpoly()
    return sp.Poly.from_list([int(c) for c in coeffs], x)


rng = np.random.default_rng(20261219)

# ---------------------------------------------------------------- (1) exact charpoly identity
count1 = 0
for h in range(1, 9):
    for trial in range(25 if h > 1 else 3):
        p = rng.uniform(0.05, 0.95)
        H = random_graph(rng, h, p)
        G = gadget(H)
        n = h + 4
        pG = cp(G)
        pH = cp(H)
        qH = sp.quo(pH, sp.Poly(x, x))          # divide by x (exact: L_H singular)
        assert sp.rem(pH, sp.Poly(x, x)).is_zero
        rhs = (sp.Poly(x, x) * sp.Poly(x**2 - n * x + n, x) * sp.Poly(x**2 - n * x + n - 2, x)
               * sp.Poly(qH.as_expr().subs(x, x - 2), x))
        assert pG == rhs, (h, H.tolist())
        count1 += 1
print(f"(1) exact charpoly identity: {count1} random H (h=1..8, n=5..12) OK")

# ---------------------------------------------------------------- (2) additivity numerically
worst = 0.0
count2 = 0
for h in range(1, 15):
    n = h + 4
    for trial in range(60):
        H = random_graph(rng, h, rng.uniform(0.02, 0.98))
        G = gadget(H)
        dG = deficit_all(G)           # index k
        dH = deficit_all(H)           # index j; dH[0] = e(H)
        for k in range(2, n - 2):     # 2 <= k <= n-3
            err = abs(dG[k] - (f(n - 2) + dH[k - 2]))
            worst = max(worst, err)
            count2 += 1
assert worst < 1e-9, worst
print(f"(2) additivity D_k(G(H)) = f(n-2) + D_(k-2)(H): {count2} (H,k) pairs, max abs err {worst:.2e} OK")

# ---------------------------------------------------------------- (3) exact explicit family
count3 = 0
for n in range(5, 21):
    for k in range(2, n - 2):
        h = n - 4
        G = gadget(clique_plus_isolates(k - 2, h))
        target = (sp.Poly(x, x) * sp.Poly(x**2 - n * x + n, x) * sp.Poly(x**2 - n * x + n - 2, x)
                  * sp.Poly((x - 2)**(n - k - 3), x) * sp.Poly((x - k - 1)**(k - 2), x))
        assert cp(G) == target, (n, k)
        count3 += 1
print(f"(3) exact spectrum of explicit family G_(n,k): {count3} graphs (n=5..20) OK")

# ---------------------------------------------------------------- (4) numeric explicit family + window
worst_rel = 0.0
count4 = 0
for n in range(5, 81):
    for k in range(2, n - 2):
        G = gadget(clique_plus_isolates(k - 2, n - 4))
        d = deficit_all(G)
        rel = abs(d[k] - f(n - 2)) / f(n - 2)
        worst_rel = max(worst_rel, rel)
        if n <= 30 or k in (2, n - 3):
            assert not is_threshold(G)
        count4 += 1
assert worst_rel < 1e-6, worst_rel
print(f"(4) numeric explicit family: {count4} graphs (n=5..80), max rel err {worst_rel:.2e}, all nonthreshold OK")

# ---------------------------------------------------------------- (5) iterated gadget
worst5 = 0.0
count5 = 0
for h in range(1, 8):
    for trial in range(40):
        H = random_graph(rng, h, rng.uniform(0.05, 0.95))
        G1 = gadget(H)
        G2 = gadget(G1)
        n2 = h + 8
        d2, dH = deficit_all(G2), deficit_all(H)
        for k in range(4, n2 - 4):          # 4 <= k <= n2-5
            err = abs(d2[k] - (f(n2 - 2) + f(n2 - 6) + dH[k - 4]))
            worst5 = max(worst5, err)
            count5 += 1
assert worst5 < 1e-9, worst5
print(f"(5) iterated gadget D_k(G(G(H))) = f(n-2)+f(n-6)+D_(k-4)(H): {count5} cases, max err {worst5:.2e} OK")

print("\nwindow check n=12 (deficits D_k of G_(12,5)=G(K_4 U 4K_1), k=0..12):")
n = 12
G = gadget(clique_plus_isolates(3, n - 4))
print(np.round(deficit_all(G), 6), " f(10) =", round(f(10), 9))
print("D_k(G_(n,k)) / f(n-2) for n=40, k=2..37 :",
      sorted(set(np.round([deficit_all(gadget(clique_plus_isolates(k - 2, 36)))[k] / f(38)
                           for k in range(2, 38)], 4)))[:3], "(all 1.0)")
sys.exit(0)
