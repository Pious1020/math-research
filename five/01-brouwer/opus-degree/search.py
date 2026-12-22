#!/usr/bin/env python3
"""
Brouwer conjecture, Phase 1 numerical extremal search (opus-degree variant).

Objective for a graph G on n vertices with m edges and Laplacian spectrum
mu_1 >= ... >= mu_n:
    f_k(G) = (mu_1 + ... + mu_k) - m - k(k+1)/2 ,   1 <= k <= n-1.
Brouwer's conjecture says f_k(G) <= 0 always. A positive value is a counterexample.

Search space restriction (this variant):
  * degree sequence is NOT split-graphic (Hammer-Simeone test fails), hence no
    realization is a split graph and none is a threshold graph;
  * G connected and complement(G) connected.
Non-splitness depends only on the degree sequence, so degree-preserving
double-edge switches keep it automatically; degree-changing edge toggles are
only accepted when the new sequence is still non-split.

Method: per (n, target k) simulated annealing on f_k with mixed moves
(85% switch, 15% toggle), spectral-signature tabu list, followed by a tabu
best-neighbour intensification phase from the chain's best graph. Every
evaluated graph updates an archive of the best value for EVERY k (the whole
spectrum comes for free from one eigvalsh call).

Usage: python3 search.py [--budget SECONDS] [--seed S] [--nmin 11] [--nmax 16]
"""
import argparse, json, math, os, random, sys, time
from collections import deque
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")


# ---------------------------------------------------------------- graph utils
def is_split_seq(deg):
    """Hammer-Simeone: d sorted desc, m = max{i: d_i >= i-1} (1-based);
    split iff sum_{i<=m} d_i == m(m-1) + sum_{i>m} d_i."""
    d = sorted(deg, reverse=True)
    m = 0
    for i, x in enumerate(d, 1):
        if x >= i - 1:
            m = i
    return sum(d[:m]) == m * (m - 1) + sum(d[m:])


def connected(nb, n):
    full = (1 << n) - 1
    seen = 1
    frontier = 1
    while frontier:
        new = 0
        f = frontier
        while f:
            low = f & -f
            v = low.bit_length() - 1
            new |= nb[v]
            f ^= low
        new &= ~seen
        seen |= new
        frontier = new
    return seen == full


def co_connected(nb, n):
    full = (1 << n) - 1
    cnb = [(~nb[v]) & full & ~(1 << v) for v in range(n)]
    return connected(cnb, n)


def graph6(nb, n):
    bits = []
    for j in range(1, n):
        for i in range(j):
            bits.append((nb[i] >> j) & 1)
    while len(bits) % 6:
        bits.append(0)
    s = chr(n + 63)
    for t in range(0, len(bits), 6):
        v = 0
        for b in bits[t:t + 6]:
            v = (v << 1) | b
        s += chr(v + 63)
    return s


def edges_of(nb, n):
    return [(i, j) for i in range(n) for j in range(i + 1, n) if (nb[i] >> j) & 1]


class G:
    """Mutable labelled graph with bitmask adjacency and live Laplacian."""
    __slots__ = ("n", "nb", "L", "edges", "m", "deg")

    def __init__(self, n, edge_list):
        self.n = n
        self.nb = [0] * n
        self.L = np.zeros((n, n))
        self.edges = []
        self.deg = [0] * n
        for (u, v) in edge_list:
            self._add(u, v)
        self.m = len(self.edges)

    def has(self, u, v):
        return (self.nb[u] >> v) & 1

    def _add(self, u, v):
        self.nb[u] |= 1 << v; self.nb[v] |= 1 << u
        L = self.L
        L[u, v] -= 1; L[v, u] -= 1; L[u, u] += 1; L[v, v] += 1
        self.edges.append((u, v) if u < v else (v, u))
        self.deg[u] += 1; self.deg[v] += 1

    def _rem(self, u, v):
        self.nb[u] &= ~(1 << v); self.nb[v] &= ~(1 << u)
        L = self.L
        L[u, v] += 1; L[v, u] += 1; L[u, u] -= 1; L[v, v] -= 1
        self.edges.remove((u, v) if u < v else (v, u))
        self.deg[u] -= 1; self.deg[v] -= 1

    def copy_edges(self):
        return list(self.edges)

    def valid(self):
        return (connected(self.nb, self.n) and co_connected(self.nb, self.n)
                and not is_split_seq(self.deg))


def spectrum_f(g):
    mu = np.linalg.eigvalsh(g.L)[::-1]
    S = np.cumsum(mu)
    k = np.arange(1, g.n + 1)
    f = S - g.m - k * (k + 1) / 2.0
    return mu, f[:-1]          # f[k-1] = f_k, k = 1..n-1


# ---------------------------------------------------------------- moves
def try_switch(g, rng):
    """Degree-preserving double edge switch. Returns undo tuple or None."""
    E = g.edges
    if len(E) < 2:
        return None
    a, b = E[rng.randrange(len(E))]
    c, d = E[rng.randrange(len(E))]
    if len({a, b, c, d}) < 4:
        return None
    if rng.random() < 0.5:
        c, d = d, c
    # ab, cd -> ac, bd
    if g.has(a, c) or g.has(b, d):
        return None
    g._rem(a, b); g._rem(c, d); g._add(a, c); g._add(b, d)
    if not (connected(g.nb, g.n) and co_connected(g.nb, g.n)):
        g._rem(a, c); g._rem(b, d); g._add(a, b); g._add(c, d)
        return None
    return ("s", a, b, c, d)


def try_toggle(g, rng):
    n = g.n
    u = rng.randrange(n); v = rng.randrange(n)
    if u == v:
        return None
    if g.has(u, v):
        g._rem(u, v); g.m -= 1; undo = ("r", u, v)
    else:
        g._add(u, v); g.m += 1; undo = ("a", u, v)
    if not g.valid():
        undo_move(g, undo)
        return None
    return undo


def undo_move(g, u):
    t = u[0]
    if t == "s":
        _, a, b, c, d = u
        g._rem(a, c); g._rem(b, d); g._add(a, b); g._add(c, d)
    elif t == "r":
        g._add(u[1], u[2]); g.m += 1
    else:
        g._rem(u[1], u[2]); g.m -= 1


def propose(g, rng, p_toggle):
    for _ in range(50):
        mv = try_toggle(g, rng) if rng.random() < p_toggle else try_switch(g, rng)
        if mv is not None:
            return mv
    return None


# ---------------------------------------------------------------- seeds
def random_valid(n, rng, p=None):
    while True:
        pp = p if p is not None else rng.uniform(0.25, 0.85)
        el = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < pp]
        g = G(n, el)
        if g.valid():
            return g


def perturbed_complete_split(n, k, rng):
    """Start at complete split graph K_k v (n-k)K_1 (an equality case f_k = 0
    for all n) and toggle random edges until it lands in the valid region."""
    base = [(i, j) for i in range(n) for j in range(i + 1, n) if i < k]
    for _ in range(200):
        g = G(n, base)
        for _ in range(rng.randint(2, 2 + n // 2)):
            u, v = rng.sample(range(n), 2)
            if g.has(u, v):
                g._rem(u, v)
            else:
                g._add(u, v)
        g.m = len(g.edges)
        if g.valid():
            return g
    return random_valid(n, rng)


# ---------------------------------------------------------------- archive
class Archive:
    def __init__(self, n):
        self.n = n
        self.best = np.full(n - 1, -np.inf)
        self.graph = [None] * (n - 1)
        self.top = [dict() for _ in range(n - 1)]  # signature -> (f, edges)

    def offer(self, g, mu, f):
        self._offer(g, mu, f, False)
        # complement duality: f_k(co-G) = f_{n-1-k}(G); the search class
        # (non-split sequence, G and co-G connected) is closed under complement.
        n = self.n
        muc = np.concatenate([n - mu[-2::-1], [0.0]])
        fc = np.concatenate([f[n - 3::-1], [-float(g.m)]])
        self._offer(g, muc, fc, True)

    def _edges(self, g, comp):
        if not comp:
            return g.copy_edges(), g.m
        n = g.n
        el = [(i, j) for i in range(n) for j in range(i + 1, n) if not (g.nb[i] >> j) & 1]
        return el, len(el)

    def _offer(self, g, mu, f, comp):
        imp = np.nonzero(f > self.best + 1e-12)[0]
        if len(imp):
            el, _ = self._edges(g, comp)
            for i in imp:
                self.best[i] = f[i]
                self.graph[i] = el
        # keep up to 8 near-best per k, distinct by spectrum
        near = np.nonzero(f > self.best - 0.25)[0]
        if len(near):
            sig = tuple(np.round(mu, 6))
            el = None
            for i in near:
                t = self.top[i]
                if sig in t:
                    continue
                if len(t) < 8 or f[i] > min(v[0] for v in t.values()):
                    if el is None:
                        el, mm = self._edges(g, comp)
                    t[sig] = (float(f[i]), el, mm)
                    if len(t) > 8:
                        worst = min(t, key=lambda s: t[s][0])
                        del t[worst]


# ---------------------------------------------------------------- chains
def anneal(g, k, arch, rng, iters, T0=0.6, T1=0.003, p_toggle=0.15, tabu_len=300):
    """SA on f_k (k 1-based; k=0 means max over 3<=k<=n-3)."""
    n = g.n
    def score(f):
        return f[k - 1] if k else f[2:n - 3].max()
    mu, f = spectrum_f(g)
    arch.offer(g, mu, f)
    cur = score(f)
    best, best_el, best_m = cur, g.copy_edges(), g.m
    tabu_q, tabu_s = deque(), set()
    for it in range(iters):
        T = T0 * (T1 / T0) ** (it / iters)
        mv = propose(g, rng, p_toggle)
        if mv is None:
            continue
        mu, f = spectrum_f(g)
        arch.offer(g, mu, f)
        s = score(f)
        sig = hash(tuple(np.round(mu, 5)))
        if sig in tabu_s and s <= best:
            undo_move(g, mv); continue
        d = s - cur
        if d >= 0 or rng.random() < math.exp(d / T):
            cur = s
            tabu_q.append(sig); tabu_s.add(sig)
            if len(tabu_q) > tabu_len:
                tabu_s.discard(tabu_q.popleft())
            if s > best:
                best, best_el, best_m = s, g.copy_edges(), g.m
        else:
            undo_move(g, mv)
    return best, best_el


def tabu_intensify(n, el, k, arch, rng, steps=150, nbhd=40, p_toggle=0.2, tabu_len=60):
    g = G(n, el)
    def score(f):
        return f[k - 1] if k else f[2:n - 3].max()
    mu, f = spectrum_f(g)
    best, best_el = score(f), g.copy_edges()
    tq, ts = deque(), set()
    for _ in range(steps):
        cand = None
        for _ in range(nbhd):
            mv = propose(g, rng, p_toggle)
            if mv is None:
                continue
            mu, f = spectrum_f(g)
            arch.offer(g, mu, f)
            s = score(f)
            sig = hash(tuple(np.round(mu, 5)))
            if (sig not in ts or s > best) and (cand is None or s > cand[0]):
                cand = (s, mv, sig)
            undo_move(g, mv)
        if cand is None:
            break
        s, mv, sig = cand
        # re-apply chosen move
        if mv[0] == "s":
            _, a, b, c, d = mv
            g._rem(a, b); g._rem(c, d); g._add(a, c); g._add(b, d)
        elif mv[0] == "r":
            g._rem(mv[1], mv[2]); g.m -= 1
        else:
            g._add(mv[1], mv[2]); g.m += 1
        tq.append(sig); ts.add(sig)
        if len(tq) > tabu_len:
            ts.discard(tq.popleft())
        if s > best:
            best, best_el = s, g.copy_edges()
    return best, best_el


# ---------------------------------------------------------------- main
def describe(n, el):
    g = G(n, el)
    mu, f = spectrum_f(g)
    deg = sorted(g.deg, reverse=True)
    conj = [sum(1 for d in g.deg if d >= i) for i in range(1, n + 1)]
    return {
        "n": n, "m": g.m, "graph6": graph6(g.nb, n), "edges": edges_of(g.nb, n),
        "degrees_sorted": deg, "conjugate_degrees": conj,
        "laplacian_spectrum": [round(float(x), 10) for x in mu],
        "f": [round(float(x), 10) for x in f],
        "split_seq": is_split_seq(g.deg), "connected": connected(g.nb, n),
        "co_connected": co_connected(g.nb, n),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--budget", type=float, default=540)
    ap.add_argument("--seed", type=int, default=20261219)
    ap.add_argument("--nmin", type=int, default=11)
    ap.add_argument("--nmax", type=int, default=16)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    np.random.seed(a.seed)
    ns = list(range(a.nmin, a.nmax + 1))
    weights = {n: n for n in ns}
    W = sum(weights.values())
    t_start = time.time()
    results = {}
    log = open(os.path.join(OUT, "search_log.txt"), "w")
    def P(*x):
        s = " ".join(str(y) for y in x)
        print(s); log.write(s + "\n"); log.flush()
    P(f"seed={a.seed} budget={a.budget}s ns={ns}")
    for n in ns:
        t_n = a.budget * weights[n] / W
        t0 = time.time()
        arch = Archive(n)
        targets = list(range(1, n // 2 + 1)) + [0]   # k > (n-1)/2 covered by duality
        rnd = 0
        evals_chain = 2500 if n <= 13 else 2000
        while time.time() - t0 < t_n:
            for k in targets:
                if time.time() - t0 >= t_n:
                    break
                kk = k if k else rng.randint(3, n - 3)
                if rng.random() < 0.5:
                    g = perturbed_complete_split(n, kk, rng)
                else:
                    g = random_valid(n, rng)
                best, el = anneal(g, k, arch, rng, evals_chain)
                tabu_intensify(n, el, k, arch, rng)
            rnd += 1
        P(f"n={n} rounds={rnd} time={time.time()-t0:.1f}s")
        for k in range(1, n):
            P(f"   k={k:2d} best f_k = {arch.best[k-1]: .6f}")
        res = {"best": {}, "top": {}}
        for k in range(1, n):
            res["best"][k] = describe(n, arch.graph[k - 1])
            res["best"][k]["k"] = k
            tops = sorted(arch.top[k - 1].values(), key=lambda v: -v[0])
            res["top"][k] = [{"f_k": v[0], "m": v[2], "graph6": graph6(G(n, v[1]).nb, n)}
                             for v in tops]
        results[n] = res
        with open(os.path.join(OUT, "witnesses.json"), "w") as fh:
            json.dump(results, fh, indent=1)
    P(f"total {time.time()-t_start:.1f}s")
    with open(os.path.join(OUT, "witnesses.json"), "w") as fh:
        json.dump(results, fh, indent=1)
    if any(results[n]["best"][k]["f"][k - 1] > 1e-9 for n in results for k in results[n]["best"]):
        P("!!! POSITIVE f_k FOUND -- check witnesses.json and run verify.py")


if __name__ == "__main__":
    main()
