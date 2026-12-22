#!/usr/bin/env python3
"""For each graph G (g6 on stdin, exactly M_4(n) edges), test whether some vertex x has G-x bridgeless and
d=3-orientable (then Lemma E gives a diameter-4 orientation of G).  Reports graphs for which NO vertex works
('E-irreducible').  Uses the parent's solver (unmodified) for the d=3 test.
Usage: python3 -I lemmaE_scan.py SOLVER < graphs.g6   (prints E-irreducible g6 lines to stdout, stats to stderr)"""
import sys, subprocess, tempfile, os
sys.path.insert(0, '/Users/piousvir/Documents/math/six/01-orient/agy')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import decode_graph6
from g6util import encode_g6
solver = sys.argv[1]
graphs = []
for line in sys.stdin:
    line = line.strip()
    if line: graphs.append(line)
subs = {}   # g6 of G-x -> None
per = []
for g in graphs:
    n, edges = decode_graph6(g)
    lst = []
    for x in range(n):
        lab = {}; k = 0
        for v in range(n):
            if v != x: lab[v] = k; k += 1
        e2 = [(lab[u], lab[v]) for u, v in edges if u != x and v != x]
        s = encode_g6(n-1, e2)
        lst.append((x, s)); subs[s] = False
    per.append(lst)
with tempfile.NamedTemporaryFile('w', delete=False, suffix='.g6') as f:
    for s in subs: f.write(s + "\n")
    path = f.name
res = subprocess.run([solver, '--target', '3'], stdin=open(path), capture_output=True, text=True)
os.unlink(path)
for ln in res.stdout.splitlines():
    p = ln.split()
    if p[0] == '1': subs[p[4]] = True
    elif p[0] == '?': print("ABORTED", ln, file=sys.stderr)
irr = 0
for g, lst in zip(graphs, per):
    if not any(subs[s] for _, s in lst):
        irr += 1; print(g)
print(f"graphs={len(graphs)} distinct G-x={len(subs)} d3-orientable G-x={sum(subs.values())} E-irreducible={irr}", file=sys.stderr)
