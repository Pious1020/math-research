#!/usr/bin/env python3
"""Mechanical check of Lemma S on all graphs with exactly M_4(n) edges, min degree 2, that have a
degree-2 vertex x with nonadjacent neighbours p,q.  For each: build G''=G-x+pq (n-1 vertices, M_4(n)-1 =
M_3(n-1) edges), obtain a diameter-3 orientation of G'' from the parent's solver (orient_solver.c, unmodified),
lift it by subdividing pq (p->x->q or q->x->p), and verify diameter <= 4 by BFS on the lifted digraph.
Usage: geng -cq -d2 n m:m | python3 -I lemmaS_check.py n SOLVER_BINARY"""
import sys, subprocess, tempfile, os
sys.path.insert(0, '/Users/piousvir/Documents/math/six/01-orient/agy')
from common import decode_graph6

def encode_g6(n, edges):
    es = set((min(u, v), max(u, v)) for u, v in edges)
    bits = []
    for v in range(1, n):
        for u in range(v):
            bits.append(1 if (u, v) in es else 0)
    while len(bits) % 6: bits.append(0)
    out = chr(63 + n)
    for i in range(0, len(bits), 6):
        val = 0
        for b in bits[i:i+6]: val = (val << 1) | b
        out += chr(63 + val)
    return out

def orient_from_mask(n, edges_g6order, hexmask):
    m = len(edges_g6order)
    mask = int(hexmask, 16)
    arcs = []
    for e, (u, v) in enumerate(edges_g6order):  # u<v
        arcs.append((v, u) if (mask >> e) & 1 else (u, v))
    return arcs

def diam_ok(N, arcs, d):
    out = [[] for _ in range(N)]
    for a, b in arcs: out[a].append(b)
    for s in range(N):
        dist = [-1]*N; dist[s] = 0; fr = [s]
        for step in range(d):
            nf = []
            for a in fr:
                for b in out[a]:
                    if dist[b] < 0: dist[b] = step+1; nf.append(b)
            fr = nf
        if min(dist) < 0: return False
    return True

n = int(sys.argv[1]); solver = sys.argv[2]
M4 = (n-3)*(n-4)//2 + 5
inst = []   # (G edges, x, p, q, g6 of G'')
total = 0
for line in sys.stdin:
    line = line.strip()
    if not line: continue
    nn, edges = decode_graph6(line)
    total += 1
    adj = [set() for _ in range(nn)]
    for u, v in edges: adj[u].add(v); adj[v].add(u)
    for x in range(nn):
        if len(adj[x]) == 2:
            p, q = sorted(adj[x])
            if q not in adj[p]:
                # relabel: remove x
                lab = {}; k = 0
                for v in range(nn):
                    if v != x: lab[v] = k; k += 1
                e2 = [(lab[u], lab[v]) for u, v in edges if u != x and v != x] + [(lab[p], lab[q])]
                e2 = [(min(a, b), max(a, b)) for a, b in e2]
                inst.append((edges, nn, x, p, q, lab, e2))
                break
print(f"n={n} total graphs={total} Lemma-S instances={len(inst)}", file=sys.stderr)
with tempfile.NamedTemporaryFile('w', delete=False, suffix='.g6') as f:
    for (_, _, _, _, _, _, e2) in inst: f.write(encode_g6(n-1, e2) + "\n")
    path = f.name
res = subprocess.run([solver, '--target', '3'], stdin=open(path), capture_output=True, text=True)
os.unlink(path)
sol = {}
for ln in res.stdout.splitlines():
    parts = ln.split()
    if parts[0] == '1': sol[parts[4]] = parts[3]
    else: print("solver non-success line:", ln, file=sys.stderr)
ok = 0; bad = 0; missing = 0
for (edges, nn, x, p, q, lab, e2) in inst:
    g6 = encode_g6(n-1, e2)
    if g6 not in sol: missing += 1; continue
    # edge order of G'' in g6 order: sorted by (v,u)
    order = sorted(set(e2), key=lambda e: (e[1], e[0]))
    arcs2 = orient_from_mask(n-1, order, sol[g6])
    inv = {v: k for k, v in lab.items()}
    pq = (lab[p], lab[q])
    arcs = []
    for a, b in arcs2:
        A, B = inv[a], inv[b]
        if {a, b} == set(pq):
            if (A, B) == (p, q): arcs += [(p, x), (x, q)]
            else: arcs += [(q, x), (x, p)]
        else: arcs.append((A, B))
    assert len(arcs) == len(edges) , (len(arcs), len(edges))
    if diam_ok(nn, arcs, 4): ok += 1
    else: bad += 1
print(f"n={n}: lifted orientations with diameter<=4: {ok}; failures: {bad}; no d=3 witness (G'' unsolved/skipped): {missing}")
