#!/usr/bin/env python3
"""
Explicit family F(n,k), k >= 2, n >= k+3, read off from the search optima.

Vertices: hubs h_1..h_{k-1} (a clique), pendant p, vertex a, vertices b, c,
and r = n-k-3 further vertices w_1..w_r.
Edges:
  * hubs pairwise adjacent;
  * p ~ h_1 only (degree 1);
  * a ~ h_2..h_{k-1} and a ~ b, a ~ c          (a is NOT adjacent to h_1);
  * b, c, w_j ~ every hub; no other edges.
Induced C4: b - a - c - h_1 - b, so the degree sequence
  (n-2)^{k-1}, k^3, (k-1)^{n-k-3}, 1
is not split-graphic; G and its complement are connected.
m = C(k-1,2) + (k-1)(n-k-1) + k + 1.
For k > (n-1)/2 the dual optimum is complement(F(n, n-1-k)).

Script: (1) checks F(n,k) reproduces the search optimum for 11<=n<=16,
2<=k<=n/2; (2) tabulates gap_k = m + k(k+1)/2 - S_k for larger n (exact
eigenvalues via the 6-cell equitable-partition quotient + known integer
eigenvalues are implicit; here plain numpy on the full matrix).
"""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def family(n, k):
    hubs = list(range(k - 1))
    p, a, b, c = k - 1, k, k + 1, k + 2
    ws = list(range(k + 3, n))
    E = [(i, j) for i in hubs for j in hubs if i < j]
    E.append((hubs[0], p))
    E += [(h, a) for h in hubs[1:]]
    E += [(a, b), (a, c)]
    E += [(h, v) for h in hubs for v in [b, c] + ws]
    return E


def gap(n, k, E):
    L = np.zeros((n, n))
    for u, v in E:
        L[u, v] -= 1; L[v, u] -= 1; L[u, u] += 1; L[v, v] += 1
    mu = np.sort(np.linalg.eigvalsh(L))[::-1]
    return len(E) + k * (k + 1) / 2 - mu[:k].sum(), mu


def main():
    W = json.load(open(os.path.join(HERE, "results", "witnesses.json")))
    out = ["# Family F(n,k) check", "", "## reproduces search optimum (gap = -f_k)", ""]
    worst = 0
    for ns in sorted(W, key=int):
        n = int(ns)
        for k in range(2, n // 2 + 1):
            if k <= (n - 1) // 2:
                E = family(n, k)
            else:  # k = n/2, n even: complement of F(n, n-1-k) by duality
                F = set(family(n, n - 1 - k))
                E = [(i, j) for i in range(n) for j in range(i + 1, n) if (i, j) not in F]
            g, _ = gap(n, k, E)
            s = -W[ns]["best"][str(k)]["f"][k - 1]
            worst = max(worst, abs(g - s))
            out.append(f"n={n} k={k}: family gap {g:.10f}  search gap {s:.10f}")
    out.append(f"\nmax |family - search| = {worst:.2e}\n")
    out.append("## gap_k(F(n,k)) for larger n\n")
    out.append("| n | " + " | ".join(f"k={k}" for k in (2, 3, 4, 5, 6, 8)) + " |")
    out.append("|---" * 7 + "|")
    for n in (16, 20, 30, 50, 100, 200, 400):
        row = []
        for k in (2, 3, 4, 5, 6, 8):
            row.append(f"{gap(n, k, family(n, k))[0]:.6f}" if n >= k + 3 else "-")
        out.append(f"| {n} | " + " | ".join(row) + " |")
    out.append("\n## k proportional to n (k = n/2 - 1)\n")
    for n in (16, 20, 30, 50, 100, 200):
        k = n // 2 - 1
        out.append(f"n={n} k={k}: gap {gap(n, k, family(n, k))[0]:.6f}")
    txt = "\n".join(out)
    print(txt)
    open(os.path.join(HERE, "results", "family_check.md"), "w").write(txt + "\n")


if __name__ == "__main__":
    main()
