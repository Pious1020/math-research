#!/usr/bin/env python3
"""Classify graphs with exactly M_4(n)=C(n-3,2)+5 edges, min degree >=2, connected.
S-reducible: some degree-2 vertex has nonadjacent neighbours (Lemma S applies, n>=8).
Residual: every degree-2 vertex lies in a triangle (neighbours adjacent), or delta>=3.
Usage: residual.py n   (reads geng output from stdin, writes residual g6 to stdout, stats to stderr)"""
import sys
sys.path.insert(0, '/Users/piousvir/Documents/math/six/01-orient/agy')
from common import decode_graph6
n = int(sys.argv[1])
tot = 0; red = 0; res = 0; res_d2 = 0; res_d3 = 0
for line in sys.stdin:
    line = line.strip()
    if not line: continue
    nn, edges = decode_graph6(line)
    adj = [set() for _ in range(nn)]
    for u, v in edges:
        adj[u].add(v); adj[v].add(u)
    tot += 1
    reducible = False
    has2 = False
    for x in range(nn):
        if len(adj[x]) == 2:
            has2 = True
            p, q = tuple(adj[x])
            if q not in adj[p]:
                reducible = True
                break
    if reducible:
        red += 1
    else:
        res += 1
        if has2: res_d2 += 1
        else: res_d3 += 1
        print(line)
print(f"n={n} total={tot} S-reducible={red} residual={res} (with deg2 in triangle: {res_d2}, delta>=3: {res_d3})", file=sys.stderr)
