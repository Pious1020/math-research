#!/usr/bin/env python3
"""
Exact certification + spectral analysis of the witnesses in results/witnesses.json.

For each best witness (n, k):
  * rebuild the graph from its exact edge list, re-check the constraints
    (non-split degree sequence via Hammer-Simeone, G and complement connected);
  * compute the integer characteristic polynomial of the Laplacian (sympy,
    Berkowitz), factor it over Q, isolate every real root in rational intervals
    of width <= 1e-15 and bound  S_k = mu_1+...+mu_k  rigorously:
        lo <= S_k <= hi,   gap_k := m + k(k+1)/2 - S_k  in [B-hi, B-lo];
    the witness is certified "strict" when B - hi > 0;
  * report structure: degree sequence, #vertices of degree n-2 (no degree n-1
    possible since co-G connected), Grone-Merris bound sum_{i<=k} d*_i,
    integral eigenvalues, mu_k - mu_{k+1}, induced 2K2 / C4 / C5 counts.
Writes results/certified.json and results/analysis.md.
"""
import itertools, json, os, sys
from fractions import Fraction
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")
sys.path.insert(0, HERE)
from search import is_split_seq, connected, co_connected  # noqa: E402

x = sp.Symbol("x")


def lap(n, edges):
    L = [[0] * n for _ in range(n)]
    for u, v in edges:
        L[u][v] -= 1; L[v][u] -= 1; L[u][u] += 1; L[v][v] += 1
    return L


def certify(n, edges, k):
    m = len(edges)
    p = sp.Matrix(lap(n, edges)).charpoly(x).as_expr()
    P = sp.Poly(p, x)
    fac = sp.factor_list(P)[1]
    roots = []   # (lo, hi, from_factor)
    for f, e in fac:
        for (a, b), mult in sp.Poly(f, x).intervals(eps=sp.Rational(1, 10**15)):
            roots += [(Fraction(int(sp.numer(a)), int(sp.denom(a))),
                       Fraction(int(sp.numer(b)), int(sp.denom(b))), f.as_expr())] * (mult * e)
    assert len(roots) == n
    roots.sort(key=lambda r: r[1], reverse=True)
    # Rigour: each root r_i lies in [lo_i, hi_i]. S_k = max over k-subsets of
    # root sums <= sum of the k largest hi_i; and any k-subset's sum of lo_i is
    # <= its root sum <= S_k. No interval-disjointness assumption needed.
    lo = sum(r[0] for r in roots[:k]); hi = sum(r[1] for r in roots[:k])
    B = Fraction(m) + Fraction(k * (k + 1), 2)
    factors = [(str(sp.factor(f.as_expr())), e) for f, e in fac]
    return {"S_k_lo": float(lo), "S_k_hi": float(hi), "gap_lo": float(B - hi),
            "gap_hi": float(B - lo), "strict_certified": B - hi > 0,
            "charpoly_factors": factors}


def induced_obstructions(n, edges):
    E = set(map(tuple, edges)) | {(v, u) for u, v in edges}
    adj = lambda a, b: (a, b) in E
    c2k2 = c4 = c5 = 0
    for q in itertools.combinations(range(n), 4):
        es = [(a, b) for a, b in itertools.combinations(q, 2) if adj(a, b)]
        if len(es) == 2 and len({*es[0], *es[1]}) == 4:
            c2k2 += 1
        if len(es) == 4 and all(sum(adj(v, w) for w in q if w != v) == 2 for v in q):
            c4 += 1
    for q in itertools.combinations(range(n), 5):
        es = [(a, b) for a, b in itertools.combinations(q, 2) if adj(a, b)]
        if len(es) == 5 and all(sum(adj(v, w) for w in q if w != v) == 2 for v in q):
            # 2-regular on 5 vertices = C5
            c5 += 1
    return c2k2, c4, c5


def main():
    W = json.load(open(os.path.join(OUT, "witnesses.json")))
    cert = {}
    lines = ["# opus-degree: certified witnesses and spectral patterns", "",
             "gap_k = m + k(k+1)/2 - S_k (positive = Brouwer holds strictly). "
             "Bounds are rigorous (rational root isolation of the integer Laplacian "
             "characteristic polynomial). GM = Grone-Merris bound sum_{i<=k} d*_i.", ""]
    lines.append("| n | k | m | gap_k (certified lower..upper) | strict | deg n-2 count | "
                 "GM - Brouwer bound | integral eigs | mu_k - mu_k+1 | 2K2/C4/C5 | degree seq |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for ns in sorted(W, key=int):
        n = int(ns)
        cert[n] = {}
        for ks in sorted(W[ns]["best"], key=int):
            k = int(ks)
            if k > n // 2:        # dual (complement) of k' = n-1-k, same value
                continue
            w = W[ns]["best"][ks]
            edges = [tuple(e) for e in w["edges"]]
            deg = [0] * n
            nb = [0] * n
            for u, v in edges:
                deg[u] += 1; deg[v] += 1; nb[u] |= 1 << v; nb[v] |= 1 << u
            ok = (not is_split_seq(deg)) and connected(nb, n) and co_connected(nb, n)
            c = certify(n, edges, k)
            c["constraints_ok"] = ok
            mu = w["laplacian_spectrum"]
            conj = w["conjugate_degrees"]
            B = len(edges) + k * (k + 1) / 2
            gm = sum(conj[:k])
            integral = sum(1 for t in mu if abs(t - round(t)) < 1e-8)
            obs = induced_obstructions(n, edges)
            c.update({"m": len(edges), "graph6": w["graph6"], "degrees_sorted": w["degrees_sorted"],
                      "spectrum": mu, "GM_bound": gm, "brouwer_bound": B,
                      "n_deg_nminus2": sum(1 for d in deg if d == n - 2),
                      "integral_eigs": integral, "mu_k_minus_mu_k1": mu[k - 1] - mu[k],
                      "induced_2K2_C4_C5": obs})
            cert[n][k] = c
            lines.append(f"| {n} | {k} | {len(edges)} | {c['gap_lo']:.12f} .. {c['gap_hi']:.12f} | "
                         f"{'yes' if c['strict_certified'] and ok else 'NO'} | {c['n_deg_nminus2']} | "
                         f"{gm - B:+.1f} | {integral}/{n} | {mu[k-1]-mu[k]:.4f} | "
                         f"{obs[0]}/{obs[1]}/{obs[2]} | {w['degrees_sorted']} |")
            print(n, k, f"gap in [{c['gap_lo']:.12f}, {c['gap_hi']:.12f}]",
                  "strict" if c["strict_certified"] else "NOT STRICT", "ok" if ok else "CONSTRAINT FAIL",
                  flush=True)
    json.dump(cert, open(os.path.join(OUT, "certified.json"), "w"), indent=1)
    open(os.path.join(OUT, "analysis_table.md"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
