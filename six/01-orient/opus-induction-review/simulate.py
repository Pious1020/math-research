"""Randomised end-to-end tests of the constructive parts of induction/proof.md.

S2: degree-two vertex and two-leaves cases, implemented literally from the
    prose (grouping, truncation, row choice, duplication), orientation built
    from templates.json, then verified (all distances <= 3, every marked
    vertex c_v<=5 on a directed triangle).
S4: the direct orientation from two groups P,Q, implemented literally,
    with adversarial (random) intermediate choices, verified the same way.
Standard library only.  Usage: python3 -I simulate.py [trials]
"""
import json, random, sys
from itertools import combinations
from collections import deque
from pathlib import Path

W = json.loads((Path(__file__).resolve().parent.parent / 'induction' / 'templates.json').read_text())
rng = random.Random(20261220)

def tripartite(shape):
    parts, v = [], 1
    for a in shape:
        parts.append(list(range(v, v + a))); v += a
    E = set()
    for P, Q in combinations(parts, 2):
        E |= {(min(p, q), max(p, q)) for p in P for q in Q}
    return v, parts, E

def template(name):
    if name[0] == '3' and '-' in name:
        shape = tuple(int(t) for t in name[:3]); i, j = int(name[4]), int(name[5])
        n, parts, E = tripartite(shape)
        p = parts[i][0]; q = parts[j][1] if i == j else parts[j][0]
        E |= {(0, p), (0, q)}
    else:
        spec = {'singletons': (3, 'uv', []), 'mixed-edge': (3, [1, 'u'], [(1, 2)]),
                'same-edge': (3, [1, 2], [(1, 2)]), 'same-2path': (4, [1, 3], [(1, 2), (2, 3)]),
                'same-3path': (5, [1, 4], [(1, 2), (2, 3), (3, 4)]),
                'star-2': (5, [1, 2], list(combinations([2, 3, 4, 5], 2))),
                'star-6': (5, [1, 'u'], list(combinations([2, 3, 4, 5], 2))),
                'marked': (5, [1, 2, 3, 4], [(1, 2)])}[name]
        a, nb, extra = spec
        n, parts, E = tripartite((a, 1, 1))
        u, v = parts[1][0], parts[2][0]
        nb = [u if t == 'u' else v if t == 'v' else t for t in nb]
        E |= {(0, t) for t in nb} | set(extra)
    Es = sorted(E); s = int(W[name], 16)
    arcs = set()
    for k, (i, j) in enumerate(Es):
        arcs.add((j, i) if s >> k & 1 else (i, j))
    return n, parts, E, arcs

def verify(n, adj, arcs, need_tri):
    out = [set() for _ in range(n)]
    for i in range(n):
        for j in adj[i]:
            if i < j:
                a = (i, j) in arcs; b = (j, i) in arcs
                assert a != b, 'edge not oriented exactly once'
                out[i if a else j].add(j if a else i)
    for s in range(n):
        d = {s: 0}; q = deque([s])
        while q:
            u = q.popleft()
            for w in out[u]:
                if w not in d: d[w] = d[u] + 1; q.append(w)
        if len(d) != n or max(d.values()) > 3: return 'distance from %d' % s
    for v in need_tri:
        if not any(v in out[b] for a in out[v] for b in out[a]): return 'triangle at %d' % v
    return None

def lift(n, adj, name, tau):
    """tau: template vertex -> list of G vertices. Orient G from template arcs."""
    tn, parts, E, tarcs = template(name)
    inv = {}
    for t, gs in tau.items():
        for g in gs: assert g not in inv; inv[g] = t
    assert len(inv) == n and set(tau) == set(range(tn))
    for (t1, t2) in E:                     # template edges must be present in G
        for g1 in tau[t1]:
            for g2 in tau[t2]: assert g2 in adj[g1], ('missing G edge', name, t1, t2)
    arcs = set()
    for g1 in range(n):
        for g2 in adj[g1]:
            if g1 < g2:
                t1, t2 = inv[g1], inv[g2]
                if (t1, t2) in tarcs: arcs.add((g1, g2))
                elif (t2, t1) in tarcs: arcs.add((g2, g1))
                else: arcs.add((g1, g2) if rng.random() < .5 else (g2, g1))
    return arcs

def comps(vs, fadj):
    seen, res = set(), []
    for v in vs:
        if v in seen: continue
        st, C = [v], []
        seen.add(v)
        while st:
            u = st.pop(); C.append(u)
            for w in fadj[u]:
                if w in vs and w not in seen: seen.add(w); st.append(w)
        res.append(C)
    return res

def degree_two_case(n, adj, fadj, x):
    p, q = sorted(adj[x])
    rest = [v for v in range(n) if v != x]
    C = sorted(comps(set(rest), fadj), key=len, reverse=True)
    assert len(C) >= 3
    parts = None
    if len(C) >= 4:
        if len(C[0]) >= 2: parts = [C[0], C[1] + C[2], sum(C[3:], [])]
        else: parts = [C[0] + C[1], C[2] + C[3], sum(C[4:], [])]
    elif len(C[1]) >= 2: parts = C
    if parts is not None:
        parts.sort(key=len, reverse=True)
        shape = tuple(min(len(P), 3) for P in parts)
        assert shape[1] >= 2 and len(parts[0]) >= 4
        ip = next(k for k, P in enumerate(parts) if p in P)
        iq = next(k for k, P in enumerate(parts) if q in P)
        if ip > iq: p, q, ip, iq = q, p, iq, ip
        name = '%d%d%d-%d%d' % (shape + (ip, iq))
        tn, tparts, _, _ = template(name)
        tau = {0: [x]}
        for k, P in enumerate(parts):
            ports = [v for v in (p, q) if v in P]
            order = ports + [v for v in P if v not in ports]
            T = tparts[k]
            for idx, t in enumerate(T):
                tau[t] = [order[idx]]
            if len(P) > len(T):        # enlarge through the last template vertex, must be ordinary
                assert order[len(T) - 1] not in (p, q)
                tau[T[-1]] = order[len(T) - 1:]
        return name, tau, {0}
    U = C[0]; u, v = C[1][0], C[2][0]
    Us = set(U)
    gU = {a: adj[a] & Us for a in U}
    def tau_for(a, Ulist, ports_map):
        tn, tparts, _, _ = template(a)
        T = tparts[0]
        tau = {0: [x], tparts[1][0]: [u], tparts[2][0]: [v]}
        Ulist = list(Ulist) + [w for w in U if w not in Ulist]
        for idx, t in enumerate(T[:-1]): tau[t] = [Ulist[idx]]
        tau[T[-1]] = [w for w in U if w not in Ulist[:len(T) - 1]]
        return tau
    if p not in Us and q not in Us:
        return 'singletons', tau_for('singletons', [], None), {0}
    if (p in Us) != (q in Us):
        if q in Us: p, q = q, p
        if q == v: u, v = v, u          # make q the first singleton
        if gU[p]:
            w = next(iter(gU[p]))
            return 'mixed-edge', tau_for('mixed-edge', [p, w], None), {0}
        others = [w for w in U if w != p]
        return 'star-6', tau_for('star-6', [p] + others[:3], None), {0, p}
    # both in U: BFS in G[U]
    prev = {p: None}; dq = deque([p])
    while dq:
        a = dq.popleft()
        for b in gU[a]:
            if b not in prev: prev[b] = a; dq.append(b)
    if q in prev:
        path = [q]
        while prev[path[-1]] is not None: path.append(prev[path[-1]])
        path.reverse()
        L = len(path) - 1
        if L <= 3:
            name = {1: 'same-edge', 2: 'same-2path', 3: 'same-3path'}[L]
            return name, tau_for(name, path, None), {0}
    assert q not in gU[p]
    if gU[p] and gU[q]:
        raise AssertionError('proof claims a 3-path exists here')
    if gU[q] and not gU[p]: pass
    else: p, q = q, p
    others = [w for w in U if w not in (p, q)]
    return 'star-2', tau_for('star-2', [p, q] + others[:2], None), {0, p}

def two_leaves_case(n, adj, fadj, c, x, u, v):
    U = [w for w in range(n) if w not in (x, u, v)]
    D = sorted(adj[x])
    assert set(D) <= set(U) and len(D) >= 3
    tn = None
    if c[x] <= 5:
        pr = next((a, b) for a, b in combinations(D, 2) if b in adj[a])
        more = [w for w in D if w not in pr][:2]
        Ulist = list(pr) + more
        name = 'marked'; ex = set()
    else:
        found = None
        for a, b in combinations(D, 2):
            if b in adj[a]: found = ('same-edge', [a, b]); break
        if not found:
            for a, b in combinations(D, 2):
                mids = [w for w in U if w in adj[a] and w in adj[b]]
                if mids: found = ('same-2path', [a, mids[0], b]); break
        assert found, 'proof claims distance <= 2 pair'
        name, Ulist = found; ex = {x}
    _, tparts, _, _ = template(name)
    T = tparts[0]
    tau = {0: [x], tparts[1][0]: [u], tparts[2][0]: [v]}
    for idx, t in enumerate(T[:-1]): tau[t] = [Ulist[idx]]
    tau[T[-1]] = [w for w in U if w not in Ulist[:len(T) - 1]]
    return name, tau, ex

def build(n, fedges):
    fadj = [set() for _ in range(n)]
    for a, b in fedges: fadj[a].add(b); fadj[b].add(a)
    adj = [set(range(n)) - fadj[i] - {i} for i in range(n)]
    c = [len(fadj[i]) for i in range(n)]
    return adj, fadj, c

def random_deg2(n):
    # x = 0 with G-neighbours p,q; F-x has >=3 components, <= n-4 edges
    x = 0; others = list(range(1, n))
    p, q = rng.sample(others, 2)
    fe = {(0, w) for w in others if w not in (p, q)}
    mode = rng.random()
    if mode < .6:   # tree on n-3 vertices + two singletons, various shapes
        U = rng.sample(others, n - 3)
        kind = rng.random()
        if kind < .15 and p in U:   # star of F[U] centred at p (star-6 / star-2 rows)
            for w in U:
                if w != p: fe.add((min(w, p), max(w, p)))
        elif kind < .3:   # double star / star around p,q style
            a, b = rng.sample(U, 2)
            if rng.random() < .5 and p in U and q in U: a, b = p, q
            fe |= {(min(a, b), max(a, b))}
            for w in U:
                if w not in (a, b):
                    t = a if rng.random() < .5 else b
                    if rng.random() < .3: t = a
                    fe.add((min(w, t), max(w, t)))
        else:
            order = U[:]; rng.shuffle(order)
            for k in range(1, len(order)):
                t = order[rng.randrange(max(0, k - 3) if rng.random() < .5 else 0, k)]
                fe.add((min(order[k], t), max(order[k], t)))
    else:           # random forest with >= 3 components
        k = rng.randint(3, 6)
        order = others[:]; rng.shuffle(order)
        for i in range(k, len(order)):
            if rng.random() < .9:
                t = order[rng.randrange(0, i)]
                fe.add((min(order[i], t), max(order[i], t)))
    return fe

def random_two_leaves(n, marked):
    x, u, v = 0, 1, 2
    U = list(range(3, n))
    d = rng.randint(n - 6, n - 4) if marked else rng.randint(3, n - 10)
    D = rng.sample(U, d)
    fe = {(0, 1), (0, 2)} | {(0, w) for w in U if w not in D}
    budget = 2 * n - 7 - len(fe)
    # adversarial: make D as independent as possible in G, then random
    cand = [(min(a, b), max(a, b)) for a, b in combinations(D, 2)]
    rng.shuffle(cand)
    for e in cand[:budget]: fe.add(e)
    budget = 2 * n - 7 - len(fe)
    others = [(min(a, b), max(a, b)) for a, b in combinations(U, 2)]
    rng.shuffle(others)
    for e in others:
        if budget <= 0: break
        if e not in fe: fe.add(e); budget -= 1
    return fe

def ok_hyp(n, adj, c):
    return all(len(adj[i]) >= 2 for i in range(n)) and sum(c) // 2 <= 2 * n - 7

def test_s2(trials):
    stats, fails = {}, []
    for t in range(trials):
        n = rng.choice([13, 13, 14, 15, 17, 20])
        if rng.random() < .65:
            fe = random_deg2(n); kind = 'deg2'
        else:
            fe = random_two_leaves(n, rng.random() < .5); kind = 'leaves'
        adj, fadj, c = build(n, fe)
        if not ok_hyp(n, adj, c): continue
        try:
            if kind == 'deg2':
                name, tau, ex = degree_two_case(n, adj, fadj, 0)
            else:
                if min(len(a) for a in adj) < 3: continue
                name, tau, ex = two_leaves_case(n, adj, fadj, c, 0, 1, 2)
            arcs = lift(n, adj, name, tau)
        except AssertionError as e:
            fails.append((kind, n, sorted(fe), str(e))); continue
        need = [w for w in range(n) if c[w] <= 5]
        assert all(c[w] > 5 or w not in ex for w in range(n)), ('exempt vertex marked', name)
        err = verify(n, adj, arcs, need)
        stats[name] = stats.get(name, 0) + 1
        if err: fails.append((kind, n, name, err))
    return stats, fails

def groups(n, adj, fadj, c):
    L = [v for v in range(n) if c[v] <= 3]
    gs = [frozenset([v]) for v in range(n) if c[v] == 0]
    for a, b in combinations(range(n), 2):
        if (c[a] <= 3 and c[b] <= 3 and not (fadj[a] & fadj[b])) or \
           (b in fadj[a] and ((c[a] == 2 and c[b] <= 4) or (c[b] == 2 and c[a] <= 4))):
            gs.append(frozenset([a, b]))
    for a, b, d in combinations(L, 3):
        if b not in fadj[a] and d not in fadj[a] and d not in fadj[b] and not (fadj[a] & fadj[b] & fadj[d]):
            gs.append(frozenset([a, b, d]))
    return gs

def s4_orient(n, adj, P, Q):
    R = [v for v in range(n) if v not in P and v not in Q]
    side = {}
    for v in P: side[v] = 0
    for v in Q: side[v] = 1
    for v in R: side[v] = 2
    arcs = set()
    for a in range(n):
        for b in adj[a]:
            if a < b:
                sa, sb = side[a], side[b]
                if sa == sb: arcs.add((a, b) if rng.random() < .5 else (b, a))
                elif (sa, sb) in ((0, 1), (1, 2), (2, 0)): arcs.add((a, b))
                else: arcs.add((b, a))
    for G_ in (P, Q):
        if len(G_) == 3:
            a, b, d = list(G_)
            for s, t in ((a, b), (b, d), (d, a)):
                arcs.discard((t, s)); arcs.add((s, t))
    if len(P) == 2:
        a, b = list(P)
        cands = [r for r in R if a in adj[r] and b in adj[r]]
        r, s = rng.sample(cands, 2)
        arcs.discard((r, a)); arcs.add((a, r))
        arcs.discard((s, b)); arcs.add((b, s))
    if len(Q) == 2:
        cq, d = list(Q)
        cands = [r for r in R if cq in adj[r] and d in adj[r]]
        r, s = rng.sample(cands, 2)
        arcs.discard((d, r)); arcs.add((r, d))
        arcs.discard((cq, s)); arcs.add((s, cq))
    return arcs

def random_s4(n):
    """Plant two groups P,Q with maximal outside non-neighbourhoods, then random edges.
    Only F with the triangle restriction H2 are kept (used by type-2 second-kind groups)."""
    for _ in range(200):
        V = list(range(n)); rng.shuffle(V)
        fe = set()
        def add(a, b): fe.add((min(a, b), max(a, b)))
        planted = []
        pos = 0
        for g in range(2):
            kind = rng.choice(['iso', 'pairL', 'pairE', 'triple'])
            if kind == 'iso': G_ = V[pos:pos + 1]
            elif kind == 'triple': G_ = V[pos:pos + 3]
            else: G_ = V[pos:pos + 2]
            pos += len(G_); planted.append((kind, G_))
        R = V[pos:]
        for kind, G_ in planted:
            if kind == 'pairL':
                a, b = G_
                if rng.random() < .3: add(a, b)
                pool = rng.sample(R, 6)
                for w in pool[:3 - ((min(a, b), max(a, b)) in fe)]: add(a, w)
                for w in pool[3:6 - ((min(a, b), max(a, b)) in fe)]: add(b, w)
            elif kind == 'pairE':
                a, b = G_; add(a, b)
                pool = rng.sample(R, 4)
                add(a, pool[0])
                for w in pool[1:4]: add(b, w)
            elif kind == 'triple':
                pool = rng.sample(R, 6)
                a, b, d = G_
                for w in pool[:3]: add(a, w)
                for w in pool[2:5]: add(b, w)
                for w in [pool[0], pool[4], pool[5]]: add(d, w)
        budget = 2 * n - 7 - len(fe)
        RR = [(min(a, b), max(a, b)) for a, b in combinations(R, 2)]
        rng.shuffle(RR)
        for e in RR[:max(0, budget)]: fe.add(e)
        adj, fadj, c = build(n, fe)
        if not ok_hyp(n, adj, c): continue
        # H2 triangle restriction (needed for type-2 second-kind groups)
        if any(c[a] <= 4 and c[b] <= 4 and fadj[a] & fadj[b] for a, b in fe): continue
        gs = groups(n, adj, fadj, c)
        pairs = [(P, Q) for P, Q in combinations(gs, 2)
                 if not (P & Q) and not any(fadj[v] & Q for v in P)]
        if pairs: return n, adj, fadj, c, pairs
    return None

def test_s4(trials):
    done, fails = 0, []
    for t in range(trials):
        n = rng.choice([13, 13, 13, 14, 16])
        res = random_s4(n)
        if not res: continue
        n, adj, fadj, c, pairs = res
        for P, Q in rng.sample(pairs, min(3, len(pairs))):
            for (A, B) in ((P, Q), (Q, P)):
                arcs = s4_orient(n, adj, list(A), list(B))
                err = verify(n, adj, arcs, range(n))
                done += 1
                if err: fails.append((n, sorted(A), sorted(B), err))
    return done, fails

if __name__ == '__main__':
    T = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
    stats, f2 = test_s2(T)
    print('S2 rows exercised:', dict(sorted(stats.items())), 'failures:', len(f2))
    for f in f2[:5]: print('  ', f)
    done, f4 = test_s4(T // 3)
    print('S4 orientations verified:', done, 'failures:', len(f4))
    for f in f4[:5]: print('  ', f)
    sys.exit(1 if f2 or f4 else 0)
