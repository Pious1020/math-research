#!/usr/bin/env python3
"""Stress-test hypotheses seen exhaustively for n<=8 (withE normalisation):
 H1: some vertex of maximum MIS-incidence is abundant (2 f(v) >= |F|+1).
 H2: at least two vertices are abundant (n>=2, graph not K1).
 H3: tight (ratio exactly 1/2) iff complete multipartite (MIS partition V).
Random G(n,p) for n=9..16, then hill-climb minimising H1 margin."""
import random, time, sys
from mis_union import analyse, rand_graph, to_g6
rng = random.Random(7); T0 = time.time()
def margins(a):
    F1 = a["F"] + 1; mi = max(a["inc"])
    h1 = max(a["f"][v] for v in range(a["n"]) if a["inc"][v] == mi) / F1
    ab = sorted((x / F1 for x in a["f"]), reverse=True)
    part = sum(bin(M).count("1") for M in a["mis"]) == a["n"]
    return h1, ab[1], a["r_withE"] == 0.5, part
cnt = 0; worst1 = (9, None); worst2 = (9, None); bad3 = 0
while time.time() - T0 < 60:
    n = rng.randint(9, 16); adj = rand_graph(n, rng.random(), rng); a = analyse(n, adj)
    h1, h2, tight, part = margins(a); cnt += 1
    if h1 < worst1[0]: worst1 = (h1, to_g6(n, adj))
    if h2 < worst2[0]: worst2 = (h2, to_g6(n, adj))
    bad3 += tight != part
print(f"random: {cnt} graphs; min H1 margin {worst1}; min 2nd-abundant ratio {worst2}; H3 mismatches {bad3}")
best = (9, None)
while time.time() - T0 < 140:
    n = rng.randint(9, 13); adj = rand_graph(n, rng.random(), rng)
    cur = margins(analyse(n, adj))[0]
    for _ in range(300):
        i, j = rng.sample(range(n), 2); adj[i] ^= 1 << j; adj[j] ^= 1 << i
        h = margins(analyse(n, adj))[0]
        if h <= cur or rng.random() < 0.03: cur = h
        else: adj[i] ^= 1 << j; adj[j] ^= 1 << i
        if cur < best[0]: best = (cur, to_g6(n, adj))
print(f"hillclimb min H1 margin {best}")
