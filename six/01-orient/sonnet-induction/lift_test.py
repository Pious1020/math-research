"""Numerical sanity check of Theorem I (domination/twin lift).
For every graph G in G(n) (e=M(n), delta>=2) that is reducible via (u,w):
  - solve G-u with strong triangle property (bin/tri_orient cert),
  - lift to G exactly as in the proof of Lemma T,
  - verify with independent BFS: diam<=3 and every vertex of degree>=n-3 lies on a directed triangle.
Usage: python3 lift_test.py n   (needs geng at GENG)
"""
import sys, subprocess
from collections import deque
GENG = '/tmp/five-deps-20261219/nauty2_9_3/geng'

def dec(g6):
    n = ord(g6[0]) - 63
    bits = []
    for ch in g6[1:]:
        v = ord(ch) - 63
        for s in range(5, -1, -1): bits.append((v >> s) & 1)
    adj = [set() for _ in range(n)]
    k = 0
    for j in range(1, n):
        for i in range(j):
            if bits[k]: adj[i].add(j); adj[j].add(i)
            k += 1
    return n, adj

def enc(n, adj):
    bits = []
    for j in range(1, n):
        for i in range(j): bits.append(1 if j in adj[i] else 0)
    while len(bits) % 6: bits.append(0)
    s = chr(n + 63)
    for k in range(0, len(bits), 6):
        v = 0
        for b in bits[k:k + 6]: v = v * 2 + b
        s += chr(v + 63)
    return s

def bridgeless_connected(n, adj, alive):
    vs = [v for v in range(n) if alive[v]]
    def conn(skip):
        seen = {vs[0]}; dq = deque([vs[0]])
        while dq:
            x = dq.popleft()
            for y in adj[x]:
                if not alive[y] or y in seen: continue
                if skip and ((x, y) == skip or (y, x) == skip): continue
                seen.add(y); dq.append(y)
        return len(seen) == len(vs)
    if not conn(None): return False
    for x in vs:
        for y in adj[x]:
            if alive[y] and x < y and not conn((x, y)): return False
    return True

def find_pair(n, adj):
    deg = [len(a) for a in adj]
    for u in range(n):
        if deg[u] != n - 3: continue
        for w in range(n):
            if w == u: continue
            if (adj[w] - {u}) - (adj[u] - {w}): continue
            if deg[w] - (1 if w in adj[u] else 0) < n - 4: continue
            alive = [True] * n; alive[u] = False
            if bridgeless_connected(n, adj, alive): return u, w
    return None

def diam_ok(n, out):
    for s in range(n):
        d = {s: 0}; dq = deque([s])
        while dq:
            x = dq.popleft()
            for y in out[x]:
                if y not in d: d[y] = d[x] + 1; dq.append(y)
        if len(d) < n or max(d.values()) > 3: return False
    return True

def main(n):
    M = (n - 2) * (n - 3) // 2 + 4
    gs = subprocess.run([GENG, '-cq', '-d2', str(n), f'{M}:{M}'], capture_output=True, text=True).stdout.split()
    jobs = []
    for g6 in gs:
        _, adj = dec(g6)
        r = find_pair(n, adj)
        if r: jobs.append((g6, adj, r))
    # solve G-u
    sub_inputs = []
    for g6, adj, (u, w) in jobs:
        keep = [x for x in range(n) if x != u]
        idx = {x: i for i, x in enumerate(keep)}
        a2 = [set(idx[y] for y in adj[x] if y != u) for x in keep]
        sub_inputs.append(enc(n - 1, a2))
    res = subprocess.run(['./bin/tri_orient', 'cert', '60', '10000'], input='\n'.join(sub_inputs) + '\n', capture_output=True, text=True).stdout.splitlines()
    assert len(res) == len(jobs)
    bad = 0
    for (g6, adj, (u, w)), line in zip(jobs, res):
        p = line.split()
        assert p[0] == '1', line
        h = int(p[3], 16)
        keep = [x for x in range(n) if x != u]
        idx = {x: i for i, x in enumerate(keep)}
        # orientation of G-u as arc list on original labels
        out = [set() for _ in range(n)]
        a2 = [set(idx[y] for y in adj[x] if y != u) for x in keep]
        e = 0
        for j in range(1, n - 1):
            for i in range(j):
                if j in a2[i]:
                    x, y = keep[i], keep[j]
                    if (h >> e) & 1: x, y = y, x
                    out[x].add(y); e += 1
        inn = [set() for _ in range(n)]
        for x in range(n):
            for y in out[x]: inn[y].add(x)
        # find triangle through w in O'
        tri = None
        for pp in out[w]:
            for q in out[pp]:
                if w in out[q]: tri = (pp, q); break
            if tri: break
        assert tri, 'w not on triangle in O\' (should not happen)'
        # lift: u clones w
        for x in out[w]: out[u].add(x)
        for x in inn[w]: out[x].add(u)
        if w in adj[u]: out[u].add(w)          # u->w
        # remaining edges at u: orient u->x (arbitrary)
        for x in adj[u]:
            if x != w and x not in adj[w]: out[u].add(x)
        ok = diam_ok(n, out)
        # triangle property
        deg = [len(a) for a in adj]
        for z in range(n):
            if deg[z] >= n - 3:
                if not any(z in out[b] for a in out[z] for b in out[a]): ok = False
        if not ok: bad += 1
    print('n=%d graphs=%d reducible=%d lifted-bad=%d' % (n, len(gs), len(jobs), bad))

if __name__ == '__main__':
    main(int(sys.argv[1]))
