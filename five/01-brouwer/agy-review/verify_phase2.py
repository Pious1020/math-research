import itertools
import numpy as np
from scipy.optimize import minimize

def laplacian(A):
    return np.diag(A.sum(axis=1)) - A

def centered_top_k_projector(L, k):
    n = L.shape[0]
    # Project out the all-ones vector 1/sqrt(n) first so P*1 = 0 even when mu_k = 0
    ones = np.ones((n, 1)) / np.sqrt(n)
    Q_perp = np.eye(n) - ones @ ones.T
    # Orthonormal basis for 1^perp
    eigvals_q, eigvecs_q = np.linalg.eigh(Q_perp)
    # The last n-1 eigenvectors span 1^perp
    B = eigvecs_q[:, 1:]  # n x (n-1)
    L_sub = B.T @ L @ B
    vals, vecs = np.linalg.eigh(L_sub)
    # vals are sorted ascending; top k are the last k
    U = B @ vecs[:, -(k):]
    P = U @ U.T
    s_k = np.sum(vals[-k:])
    return P, s_k

def compute_terms(A, P):
    n = A.shape[0]
    d = np.diag(P)
    c_mat = np.zeros((n, n))
    h_mat = np.zeros((n, n))
    a_mat = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            a = d[i] + d[j] - 2 * P[i, j]
            h = abs(d[i] - d[j])
            e = A[i, j]
            c = (abs(a - 2 * e) - h) / 2.0
            c_mat[i, j] = c_mat[j, i] = c
            h_mat[i, j] = h_mat[j, i] = h
            a_mat[i, j] = a_mat[j, i] = a
            # Check alternative formulas for c
            if e == 0:
                c_alt = min(d[i], d[j]) - P[i, j]
            else:
                c_alt = 1.0 - max(d[i], d[j]) + P[i, j]
            assert abs(c - c_alt) < 1e-11, f"c mismatch: {c} vs {c_alt}"
    return d, c_mat, h_mat, a_mat

def test_identities_exhaustive(max_n=6):
    print(f"Testing identities exhaustively up to n={max_n}...")
    min_cross_c = float("inf")
    min_hc = float("inf")
    for n in range(2, max_n + 1):
        pairs = list(itertools.combinations(range(n), 2))
        num_pairs = len(pairs)
        for bits in range(1 << num_pairs):
            A = np.zeros((n, n), dtype=float)
            m = 0
            for idx, (u, v) in enumerate(pairs):
                if (bits >> idx) & 1:
                    A[u, v] = A[v, u] = 1.0
                    m += 1
            L = laplacian(A)
            for k in range(1, n):
                P, s_k = centered_top_k_projector(L, k)
                assert np.linalg.norm(P @ np.ones(n)) < 1e-11
                assert np.linalg.norm(P @ P - P) < 1e-11
                assert abs(np.trace(P @ L) - s_k) < 1e-10
                Delta = m + k * (k + 1) / 2.0 - s_k
                d, c_mat, h_mat, _ = compute_terms(A, P)
                iu = np.triu_indices(n, 1)
                c_vals = c_mat[iu]
                h_vals = h_mat[iu]
                rhs = np.sum(c_vals ** 2 + h_vals * c_vals)
                assert abs(Delta - rhs) < 1e-10, f"Identity failed: {Delta} vs {rhs}"
                hc_sum = np.sum(h_vals * c_vals)
                min_hc = min(min_hc, hc_sum)
                assert hc_sum >= -1e-10, f"hc_sum negative: {hc_sum}"

                # Check prefix crossing sum identity and nonnegativity
                order = np.argsort(-d, kind="mergesort")
                for r in range(1, n):
                    S = set(order[:r])
                    Sbar = set(order[r:])
                    cross_c = sum(c_mat[i, j] for i in S for j in Sbar)
                    # Build H
                    A_H = np.zeros((n, n), dtype=float)
                    Ecut = 0
                    for i in S:
                        for j in S:
                            if i < j:
                                A_H[i, j] = A_H[j, i] = 1.0
                    for i in S:
                        for j in Sbar:
                            if A[i, j] == 1.0:
                                A_H[i, j] = A_H[j, i] = 1.0
                                Ecut += 1
                    L_H = laplacian(A_H)
                    formula = len(S) * k + Ecut - np.trace(P @ L_H)
                    assert abs(cross_c - formula) < 1e-10, f"Cross c mismatch: {cross_c} vs {formula}"
                    min_cross_c = min(min_cross_c, cross_c)
                    assert cross_c >= -1e-10, f"Cross c negative: {cross_c}"
    print(f"All identities passed! min_cross_c={min_cross_c:.6e}, min_hc={min_hc:.6e}")

def optimize_pairwise_bounds():
    print("\nOptimizing exact pairwise sum-of-squares bounds...")
    # Case 1: Low edge uv (d_v <= d_u <= 1/2) AND u nonadjacent to high w (d_w > 1/2)
    # Variables: d_u in [0, 0.5], P_uv in [-d_u, d_u], P_uw
    # Constraints: P_uv^2 + P_uw^2 <= d_u*(1-d_u), d_u^2 - P_uv^2 >= 0 (actually d_v >= P_uv^2/d_u and d_v <= d_u => |P_uv| <= d_u)
    # Objective: (1 - d_u + P_uv)^2 + (d_u - P_uw)^2
    def obj_case1(x):
        du, puv, puw = x
        return (1.0 - du + puv)**2 + (du - puw)**2

    cons1 = [
        {"type": "ineq", "fun": lambda x: x[0] * (1.0 - x[0]) - x[1]**2 - x[2]**2},
        {"type": "ineq", "fun": lambda x: x[0]**2 - x[1]**2},  # |puv| <= du
    ]
    best1 = float("inf")
    best_x1 = None
    for du0 in [0.4, 0.45, 0.49]:
        for puv0 in [-0.4, -0.35]:
            for puw0 in [0.2, 0.3]:
                res = minimize(obj_case1, [du0, puv0, puw0], bounds=[(0.01, 0.5), (-0.5, 0.5), (-0.5, 0.5)], constraints=cons1, method="SLSQP", options={"ftol": 1e-13})
                if res.success and res.fun < best1:
                    best1 = res.fun
                    best_x1 = res.x
    print(f"Case 1 (low edge + u nonadj high): min(c_uv^2 + c_uw^2) = {best1:.10f}, sqrt={np.sqrt(best1):.8f}, x={best_x1}")

    # Case 2: Low edge uv (d_v <= d_u <= 1/2) AND another low edge yw (y in {u,v}, d_w <= 1/2)
    # For y in {u,v}, |P_uv| <= sqrt(d_u d_v) <= 1/2, d_y <= 0.5, d_w <= 0.5.
    # Actually we also have P_uv^2 + P_yw^2 <= d_y*(1-d_y) <= 1/4!
    # Wait: if y = u, P_uv >= -d_u; if y = v, P_uv >= -sqrt(d_u d_v) >= -d_u >= -1/2 (still no constraint beyond d_y(1-d_y) if d_u=1/2).
    # Objective: (1 - d_u + P_uv)^2 + (1 - max(d_y, d_w) + P_yw)^2 >= (1/2 + P_uv)^2 + (1/2 + P_yw)^2
    # Wait: if y = u, d_u could be < 1/2, making (1-d_u+P_uv) LARGER, so worst case is d_u = 1/2, d_w = 1/2!
    def obj_case2(x):
        puv, pyw = x
        return (0.5 + puv)**2 + (0.5 + pyw)**2
    cons2 = [{"type": "ineq", "fun": lambda x: 0.25 - x[0]**2 - x[1]**2}]
    res2 = minimize(obj_case2, [-0.35, -0.35], bounds=[(-0.5, 0.5), (-0.5, 0.5)], constraints=cons2, method="SLSQP", options={"ftol": 1e-13})
    print(f"Case 2 (two sharing low edges): min(c_uv^2 + c_yw^2) = {res2.fun:.10f}, x={res2.x}")

    # Case 3: Two disjoint low edges u1v1 and u2v2 (du1, du2 <= 1/2, u1u2 nonedge)
    # Variables: du1, du2, p1 (=Pu1v1), p2 (=Pu2v2), p12 (=Pu1u2)
    # Constraints:
    #   p1^2 + p12^2 <= du1*(1-du1)
    #   p2^2 + p12^2 <= du2*(1-du2)
    #   |p1| <= du1, |p2| <= du2
    # Objective: (1 - du1 + p1)^2 + (1 - du2 + p2)^2 + (min(du1, du2) - p12)^2
    def obj_case3(x):
        du1, du2, p1, p2, p12 = x
        return (1 - du1 + p1)**2 + (1 - du2 + p2)**2 + (min(du1, du2) - p12)**2
    cons3 = [
        {"type": "ineq", "fun": lambda x: x[0]*(1-x[0]) - x[2]**2 - x[4]**2},
        {"type": "ineq", "fun": lambda x: x[1]*(1-x[1]) - x[3]**2 - x[4]**2},
        {"type": "ineq", "fun": lambda x: x[0]**2 - x[2]**2},
        {"type": "ineq", "fun": lambda x: x[1]**2 - x[3]**2},
    ]
    res3 = minimize(obj_case3, [0.46, 0.46, -0.4, -0.4, 0.25], bounds=[(0.01, 0.5), (0.01, 0.5), (-0.5, 0.5), (-0.5, 0.5), (-0.5, 0.5)], constraints=cons3, method="SLSQP", options={"ftol": 1e-13})
    print(f"Case 3 (two disjoint low edges): min sum of 3 c^2 = {res3.fun:.10f}, x={res3.x}")

    # Case 4: Both low edge uv (du <= 1/2) AND high nonedge xy (dx > 1/2) AND ux nonedge OR edge!
    # Wait: EITHER ux is an edge OR ux is a nonedge!
    # If ux is an edge: c_ux = 1 - dx + P_ux
    # If ux is a nonedge: c_ux = du - P_ux
    # Constraints:
    #   P_uv^2 + P_ux^2 <= du*(1-du), |P_uv| <= du
    #   P_xy^2 + P_ux^2 <= dx*(1-dx), |P_xy| <= 1-dx
    # Minimize c_uv^2 + c_xy^2 + c_ux^2 over both cases!
    for ux_edge in [0, 1]:
        def obj_case4(x, edge=ux_edge):
            du, dx, puv, pxy, pux = x
            c_uv = 1 - du + puv
            c_xy = dx - pxy
            c_ux = (1 - dx + pux) if edge else (du - pux)
            return c_uv**2 + c_xy**2 + c_ux**2
        cons4 = [
            {"type": "ineq", "fun": lambda x: x[0]*(1-x[0]) - x[2]**2 - x[4]**2},
            {"type": "ineq", "fun": lambda x: x[1]*(1-x[1]) - x[3]**2 - x[4]**2},
            {"type": "ineq", "fun": lambda x: x[0]**2 - x[2]**2},
            {"type": "ineq", "fun": lambda x: (1-x[1])**2 - x[3]**2},
        ]
        res4 = minimize(obj_case4, [0.46, 0.54, -0.4, 0.4, 0.2 if not ux_edge else -0.2],
                        bounds=[(0.01, 0.5), (0.5, 0.99), (-0.5, 0.5), (-0.5, 0.5), (-0.5, 0.5)],
                        constraints=cons4, method="SLSQP", options={"ftol": 1e-13})
        print(f"Case 4 (both, ux_edge={ux_edge}): min sum of 3 c^2 = {res4.fun:.10f}, x={res4.x}")

if __name__ == "__main__":
    test_identities_exhaustive(max_n=6)
    optimize_pairwise_bounds()
