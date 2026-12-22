"""Independent re-check of templates.json.

Graphs are rebuilt from the prose of induction/proof.md section 1 (not from
templates.py), distances by BFS, triangles by explicit search.  Then every
template is blown up exactly as section 2 uses it (duplicate the designated
vertex into several copies; in star rows the copies also form a clique with
2,3,4 in G, which is an extra edge set and may be oriented arbitrarily) and the
lifted orientation is re-verified.  Uses only the standard library.
"""
import json, random, sys
from itertools import combinations
from collections import deque
from pathlib import Path

W = json.loads((Path(__file__).resolve().parent.parent / 'induction' / 'templates.json').read_text())

def tripartite(shape):
    parts, v = [], 1
    for a in shape:
        parts.append(list(range(v, v + a))); v += a
    E = set()
    for P, Q in combinations(parts, 2):
        for p in P:
            for q in Q:
                E.add((min(p, q), max(p, q)))
    return v, parts, E

def orient(n, E, hexs):
    Es = sorted(E)
    s = int(hexs, 16)
    assert s < 1 << len(Es), 'witness too long'
    out = [set() for _ in range(n)]
    for k, (i, j) in enumerate(Es):
        if s >> k & 1: i, j = j, i
        out[i].add(j)
    return out

def dist_ok(out):
    n = len(out)
    for s in range(n):
        d = {s: 0}; q = deque([s])
        while q:
            u = q.popleft()
            for w in out[u]:
                if w not in d: d[w] = d[u] + 1; q.append(w)
        if len(d) != n or max(d.values()) > 3: return False
    return True

def tri(out, v):
    return any(v in out[b] for a in out[v] for b in out[a])

rows = {}
# first family, from prose: any two distinct neighbours of x, one row per unordered pair of part indices
for shape in [(3,2,1),(3,2,2),(3,3,1),(3,3,2),(3,3,3)]:
    for i in range(3):
        for j in range(i, 3):
            if i == j and shape[i] < 2: continue
            n, parts, E = tripartite(shape)
            p = parts[i][0]; q = parts[j][1] if i == j else parts[j][0]
            E = E | {(0, p), (0, q)}
            rows['%d%d%d-%d%d' % (shape + (i, j))] = (n, E, {0}, parts, (p, q))
# (a,1,1) table, typed from the proof's table
table = [('singletons',3,'uv',[], {0}),
         ('mixed-edge',3,[1,'u'],[(1,2)], {0}),
         ('same-edge',3,[1,2],[(1,2)], {0}),
         ('same-2path',4,[1,3],[(1,2),(2,3)], {0}),
         ('same-3path',5,[1,4],[(1,2),(2,3),(3,4)], {0}),
         ('star-2',5,[1,2],list(combinations([2,3,4,5],2)), {0,1}),
         ('star-6',5,[1,'u'],list(combinations([2,3,4,5],2)), {0,1}),
         ('marked',5,[1,2,3,4],[(1,2)], set())]
for name, a, nb, extra, ex in table:
    n, parts, E = tripartite((a,1,1))
    u, v = parts[1][0], parts[2][0]
    nb = [u if t == 'u' else v if t == 'v' else t for t in nb]
    E = E | {(0, t) for t in nb} | {tuple(sorted(e)) for e in extra}
    rows[name] = (n, E, ex, parts, tuple(nb))

assert sorted(rows) == sorted(W), set(rows) ^ set(W)
bad = []
for name, (n, E, ex, parts, ports) in rows.items():
    out = orient(n, E, W[name])
    if not dist_ok(out): bad.append((name, 'diameter'))
    for v in range(n):
        if v not in ex and not tri(out, v): bad.append((name, 'triangle', v))
    # every non-port vertex other than x in a part of size 3 (first family) / last vertex of U must be on a triangle
print('base rows checked:', len(rows), 'failures:', bad)

# Blow-ups exactly as used in section 2.
rng = random.Random(1)
def blowup(n, E, out, dup, k, clique_with=None):
    # replace vertex dup by k copies (dup itself is copy 0); copies independent in template
    new = list(range(n, n + k - 1))
    o = [set(s) for s in out] + [set() for _ in new]
    for c in new:
        o[c] = set(out[dup])
        for w in range(n):
            if dup in out[w]: o[w].add(c)
    copies = [dup] + new
    if clique_with is not None:      # extra G edges among copies: orient arbitrarily
        for a, b in combinations(copies, 2):
            if rng.random() < .5: o[a].add(b)
            else: o[b].add(a)
    return o, copies

fails = []
for name, (n, E, ex, parts, ports) in rows.items():
    out = orient(n, E, W[name])
    if '-' in name and name[0] == '3':
        cand = [v for P in parts for v in P if v not in ports]
        for dup in cand:
            for k in (2, 3, 7):
                o, cps = blowup(n, E, out, dup, k)
                if not dist_ok(o): fails.append((name, dup, k, 'dist'))
                for v in range(len(o)):
                    if v != 0 and not tri(o, v): fails.append((name, dup, k, 'tri', v))
    else:
        U = parts[0]; dup = U[-1]
        assert dup not in ports
        for k in (2, 3, 8):
            o, cps = blowup(n, E, out, dup, k, clique_with=True if name.startswith('star') else None)
            if not dist_ok(o): fails.append((name, k, 'dist'))
            for v in range(len(o)):
                if v not in ex and not tri(o, v): fails.append((name, k, 'tri', v))
print('blow-up checks failures:', fails)
sys.exit(1 if bad or fails else 0)
