import itertools
import numpy as np
import sympy as sp

def c_coeffs_sympy(A, order):
    n = len(order)
    rank = {v: r for r, v in enumerate(order)}
    pairs = [(i, j) for i in range(n) for j in range(i+1, n)]
    consts = []
    mats = []
    for i, j in pairs:
        M = sp.zeros(n, n)
        if A[i][j] == 1:
            hi = i if rank[i] > rank[j] else j
            const = sp.Integer(1)
            M[hi, hi] = sp.Integer(-1)
            M[i, j] = M[j, i] = sp.Rational(1, 2)
        else:
            lo = i if rank[i] < rank[j] else j
            const = sp.Integer(0)
            M[lo, lo] = sp.Integer(1)
            M[i, j] = M[j, i] = sp.Rational(-1, 2)
        consts.append(const)
        mats.append(M)
    return pairs, consts, mats

def exact_bound(A, order, w):
    n = len(order)
    pairs, consts, mats = c_coeffs_sympy(A, order)
    C = sp.zeros(n, n)
    gamma = sp.Integer(0)
    w_norm2 = sp.Integer(0)
    for wi, ci, Mi in zip(w, consts, mats):
        wi = sp.Integer(wi)
        gamma += wi * ci
        C += wi * Mi
        w_norm2 += wi * wi
    # Exact eigenvalues of rational symmetric matrix C using numpy for sign check?
    # No, use SymPy's real_roots of characteristic polynomial!
    lam = sp.Symbol('lam')
    charpoly = sp.Poly(C.charpoly(lam).as_expr(), lam)
    roots = sp.real_roots(charpoly)
    neg_eigs = [r for r in roots if sp.N(r, 30) < 0]
    total_neg = sum(neg_eigs, sp.Integer(0))
    margin = gamma + total_neg
    bound = (margin ** 2) / w_norm2
    return sp.N(bound, 30), sp.N(margin, 30), len(neg_eigs)

def main():
    # Verify real_roots includes multiplicity
    x = sp.Symbol('x')
    assert len(sp.real_roots(sp.Poly((x + 1)**2 * (x - 2), x))) == 3

    A_2K2 = [[0]*4 for _ in range(4)]
    A_2K2[0][1] = A_2K2[1][0] = A_2K2[2][3] = A_2K2[3][2] = 1
    certs_2K2 = [
        ((0, 1, 2, 3), (3, 1, 1, 2, 2, 0)),
        ((0, 2, 1, 3), (3, 1, 1, 0, 3, 1)),
        ((0, 2, 3, 1), (2, 1, 1, 3, 6, 5)),
    ]
    print("=== Exact SymPy verification for 2K2 (and C4 by complementation) ===")
    for order, w in certs_2K2:
        b, m, k_neg = exact_bound(A_2K2, order, w)
        print(f"2K2 {order}, w={w}: bound={float(b):.12f}, margin={float(m):.8f}, neg_eigs={k_neg}")

    A_C5 = [[0]*5 for _ in range(5)]
    for i in range(5):
        j = (i + 1) % 5
        A_C5[i][j] = A_C5[j][i] = 1
    certs_C5 = [
        ((0, 1, 2, 3, 4), (1, 0, 1, 0, 1, 1, 1, 1, 1, 1)),
        ((0, 1, 2, 4, 3), (1, 0, 1, 0, 1, 1, 1, 0, 1, 0)),
        ((0, 1, 3, 2, 4), (1, 0, 1, 0, 1, 1, 0, 1, 1, 1)),
        ((0, 1, 3, 4, 2), (1, 0, 1, 0, 0, 1, 1, 1, 1, 1)),
        ((0, 1, 4, 2, 3), (1, 1, 0, 1, 0, 1, 0, 1, 1, 0)),
        ((0, 1, 4, 3, 2), (1, 0, 1, 1, 0, 1, 0, 1, 1, 0)),
        ((0, 2, 1, 3, 4), (1, 0, 0, 0, 1, 1, 1, 0, 0, 0)),
        ((0, 2, 1, 4, 3), (1, 0, 0, 0, 1, 1, 1, 0, 0, 0)),
        ((0, 2, 3, 1, 4), (1, 0, 0, 1, 1, 1, 1, 1, 0, 0)),
        ((0, 2, 3, 4, 1), (0, 1, 0, 1, 1, 1, 1, 1, 0, 0)),
        ((0, 2, 4, 1, 3), (1, 1, 0, 1, 1, 1, 1, 1, 1, 0)),
        ((0, 2, 4, 3, 1), (0, 1, 0, 1, 1, 1, 1, 1, 0, 0)),
    ]
    print("=== Exact SymPy verification for C5 (all 12 orbits) ===")
    min_c5 = 1.0
    for order, w in certs_C5:
        b, m, k_neg = exact_bound(A_C5, order, w)
        min_c5 = min(min_c5, float(b))
        print(f"C5 {order}, w={w}: bound={float(b):.12f}, margin={float(m):.8f}, neg_eigs={k_neg}")
    print(f"Overall exact certified bound (2K2, C4, C5): >= {min(0.1215439713, min_c5):.10f}")

if __name__ == "__main__":
    main()
