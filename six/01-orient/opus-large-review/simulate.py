"""Executable test of the constructions in sections 4-6 of ../proof.md at n=512.

For adversarial graphs in each case, follow the proof's recipe literally (prescribed arcs,
then the stated random completion) and check directed diameter <= 3 with Boolean matrix powers.
Also checks each graph's hypotheses (edge count >= C(n-2,2)+4, min degree >= 2, case membership).
"""
import numpy as np, itertools, sys
from math import comb

rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
N = 512

def diam_ok(D, k=3):
    n = D.shape[0]
    R = (D | np.eye(n, dtype=bool)).astype(np.float32)
    P = R.copy()
    for _ in range(k - 1):
        P = ((P @ R) > 0).astype(np.float32)
    return bool(P.all())

def check_hyp(G, label):
    n = G.shape[0]
    m = int(G.sum()) // 2
    assert m >= comb(n - 2, 2) + 4, (label, m, comb(n - 2, 2) + 4)
    assert G.sum(1).min() >= 2, label
    low = [v for v in range(n) if G[v].sum() < n / 4]
    return m, low

def orient_uniform(G, D, fixed, verts=None):
    """orient every edge of G[verts] not already fixed, uniformly."""
    n = G.shape[0]
    vs = range(n) if verts is None else sorted(verts)
    for u, v in itertools.combinations(vs, 2):
        if G[u, v] and not fixed[u, v]:
            if rng.random() < .5: D[u, v] = True
            else: D[v, u] = True
            fixed[u, v] = fixed[v, u] = True

def arc(D, fixed, G, u, v):
    assert G[u, v], ('not an edge', u, v)
    assert not fixed[u, v] or D[u, v], ('conflict', u, v)
    D[u, v] = True; fixed[u, v] = fixed[v, u] = True

def complete_rest(G, D, fixed):
    orient_uniform(G, D, fixed)

def common(G, u, v, verts):
    return [w for w in verts if w != u and w != v and G[u, w] and G[v, w]]

# ---------------- section 4 ----------------
def sec4(t, poor_kind, c=2):
    """x=0 low of degree t; poor pair {P0,Q0} in H.  poor_kind: 'pq' (pair = both x-nbrs),
    'p'  (pair meets p only), 'q' (meets q only), 'none'."""
    n = N; G = np.ones((n, n), bool); np.fill_diagonal(G, False)
    x = 0; H = list(range(1, n))
    u, v = 1, 2  # poor pair
    others = [w for w in H if w not in (u, v)]
    rng.shuffle(others)
    C0 = others[:c]; Ap = others[c:128 - 0]  # N(u) in others = C0 + Ap, |N_H(u)| = 128
    Ap = others[c:128]
    Nu = set(C0) | set(Ap)
    for w in others:
        if w not in Nu: G[u, w] = G[w, u] = False       # u misses everything outside its nbhd
    for w in Ap: G[v, w] = G[w, v] = False               # v misses u's private nbrs
    G[u, v] = G[v, u] = False
    # x
    G[x, :] = G[:, x] = False
    if poor_kind == 'pq': nb = [u, v]
    elif poor_kind == 'p': nb = [u, others[200]]
    elif poor_kind == 'q': nb = [others[200], v]
    else: nb = [others[200], others[201]]
    extra = [w for w in others[210:] if w not in nb][: t - len(nb)]
    for w in nb + extra: G[x, w] = G[w, x] = True
    m, low = check_hyp(G, 'sec4')
    assert low == [x], low
    p, q = nb[0], nb[1]
    D = np.zeros_like(G); fixed = np.zeros_like(G)
    pairs_poor = [(a, b) for a, b in [(u, v)] if len(common(G, a, b, H)) < n / 10]
    for (a, b) in pairs_poor:
        if p in (a, b) or q in (a, b):
            if {a, b} == {p, q}: s, e = p, q
            elif p in (a, b): s, e = p, (b if a == p else a)
            else: s, e = (b if a == q else a), q
            if G[s, e]: arc(D, fixed, G, s, e)
            else:
                w = common(G, s, e, H)[0]
                arc(D, fixed, G, s, w); arc(D, fixed, G, w, e)
    orient_uniform(G, D, fixed, H)
    arc(D, fixed, G, q, x); arc(D, fixed, G, x, p)
    complete_rest(G, D, fixed)
    return diam_ok(D), m

# ---------------- section 5 ----------------
def sec5(d, e, i, ncommon, star=False):
    n = N; G = np.ones((n, n), bool); np.fill_diagonal(G, False)
    x, y = 0, 1; H = list(range(2, n))
    G[x, :] = G[:, x] = False; G[y, :] = G[:, y] = False
    if i: G[x, y] = G[y, x] = True
    hb, hc = d - i, e - i
    pool = H[:]; rng.shuffle(pool)
    Cm = pool[:ncommon]; Bo = pool[ncommon:ncommon + hb - ncommon]; Co = pool[hb:hb + hc - ncommon]
    B = Cm + Bo; C = Cm + Co
    for w in B: G[x, w] = G[w, x] = True
    for w in C: G[y, w] = G[w, y] = True
    budget = d + e - i - 4
    # spend missing edges adversarially between B-private and C-private parts
    if star and ncommon == 0:
        centre = B[0]
        cand = [(b, c) for b in B for c in C if b != centre]
    else:
        cand = [(b, c) for b in Bo for c in Co]
    rng.shuffle(cand)
    for (b, c) in cand[:budget]: G[b, c] = G[c, b] = False
    m, low = check_hyp(G, 'sec5')
    assert sorted(low) == [x, y], low
    D = np.zeros_like(G); fixed = np.zeros_like(G)
    ok = lambda b, c: b == c or G[b, c]
    if i:
        px, qy = next((b, c) for b in B for c in C if ok(b, c))
        arc(D, fixed, G, y, x)
        if px != qy: arc(D, fixed, G, px, qy)
        qx = next(b for b in B if b != px); py = next(c for c in C if c != qy)
    else:
        found = None
        for (b1, c1) in [(b, c) for b in B for c in C if ok(b, c)]:
            for (b2, c2) in [(b, c) for b in B for c in C if ok(b, c)]:
                if b1 != b2 and c1 != c2: found = (b1, c1, b2, c2); break
            if found: break
        b1, c1, b2, c2 = found
        px, qy, qx, py = b1, c1, b2, c2
        if b1 != c1: arc(D, fixed, G, b1, c1)
        if b2 != c2: arc(D, fixed, G, c2, b2)
    arc(D, fixed, G, x, px); arc(D, fixed, G, qx, x)
    arc(D, fixed, G, y, py); arc(D, fixed, G, qy, y)
    orient_uniform(G, D, fixed, H)
    complete_rest(G, D, fixed)
    return diam_ok(D), m

# ---------------- section 6 ----------------
def sec6(b, a_mode, missing_spec):
    """x=0 (N(x)={a,y}), y=1, J = N(y) in H of size b.  a_mode in {'W','Jgood','Jbad'}.
    missing_spec(G,J,W,a) removes <= b-2 edges inside H."""
    n = N; G = np.ones((n, n), bool); np.fill_diagonal(G, False)
    x, y = 0, 1; H = list(range(2, n))
    G[x, :] = G[:, x] = False; G[y, :] = G[:, y] = False
    pool = H[:]; rng.shuffle(pool)
    J = pool[:b]; W = pool[b:]
    a = W[0] if a_mode == 'W' else J[0]
    for (s, e) in [(x, a), (x, y)] + [(y, j) for j in J]: G[s, e] = G[e, s] = True
    removed = missing_spec(G, J, W, a)
    assert removed <= b - 2
    m, low = check_hyp(G, 'sec6')
    assert sorted(low) == [x, y], low
    D = np.zeros_like(G); fixed = np.zeros_like(G)
    adjW = lambda j: all(G[j, w] for w in W)
    if a in J and adjW(a): q = a
    else:
        q = next(j for j in J if j != a and adjW(j) and G[j, a])
    P = [j for j in J if j != q]
    p0 = next(p for p in P if G[q, p] and p != a)
    arc(D, fixed, G, a, x); arc(D, fixed, G, x, y); arc(D, fixed, G, q, y)
    for p in P: arc(D, fixed, G, y, p)
    if q != a: arc(D, fixed, G, q, a)
    for w in W:
        if w != a: arc(D, fixed, G, w, q)
    arc(D, fixed, G, p0, q)
    if b == 2:
        for w in W: arc(D, fixed, G, p0, w)
        orient_uniform(G, D, fixed, W)  # random tournament
    else:
        for w in W:
            nb = [p for p in P if G[w, p]]
            assert nb
            while True:
                inc = rng.random(len(nb)) < .5
                if inc.any(): break
            for p, I in zip(nb, inc):
                if I: arc(D, fixed, G, p, w)
                else: arc(D, fixed, G, w, p)
        orient_uniform(G, D, fixed, [v for v in H if v != q])
    complete_rest(G, D, fixed)
    return diam_ok(D), m

def none_missing(G, J, W, a): return 0

def miss_J_to_a(G, J, W, a):
    # every J-vertex except two misses a (a in W): b-2 missing edges
    k = 0
    for j in J[2:]:
        G[j, a] = G[a, j] = False; k += 1
    return k

def miss_Jbad(G, J, W, a):
    # a=J[0] misses W[1]; then J[1..] reject via missing to a or W, leaving exactly 2 candidates
    b = len(J); k = 0
    G[a, W[1]] = G[W[1], a] = False; k += 1
    for idx, j in enumerate(J[1:b - 2]):
        if k >= b - 2: break
        if idx % 2: G[j, a] = G[a, j] = False
        else: G[j, W[2 + idx]] = G[W[2 + idx], j] = False
        k += 1
    return k

def miss_q_poor(G, J, W, a):
    # all missing edges inside J at one vertex, so q has few P-neighbours
    b = len(J); k = 0
    for j in J[2:]:
        if k >= b - 2: break
        G[J[1], j] = G[j, J[1]] = False; k += 1
    return k

def miss_W_to_P(G, J, W, a):
    # one W vertex misses all but one J vertex (b-1 > b-2 not allowed) -> misses b-2 of J
    k = 0
    for j in J[2:]:
        G[W[3], j] = G[j, W[3]] = False; k += 1
    return k

tests = []
for kind in ['pq', 'p', 'q', 'none']:
    for t in [2, 3]:
        tests.append(('sec4 t=%d poor-pair %s' % (t, kind), lambda t=t, kind=kind: sec4(t, kind)))
tests.append(('sec4 t=10 poor pair pq', lambda: sec4(10, 'pq')))
tests.append(('sec4 t=40 poor pair pq', lambda: sec4(40, 'pq', c=40)))
for (d, e, i, nc, star) in [(2, 2, 0, 0, False), (2, 2, 0, 1, False), (3, 3, 0, 0, True), (10, 10, 0, 0, True),
                            (10, 12, 0, 1, False), (10, 12, 0, 2, False), (3, 3, 1, 0, False), (3, 40, 1, 0, False),
                            (60, 3, 1, 1, False), (120, 120, 0, 0, True), (120, 120, 1, 0, False)]:
    tests.append(('sec5 d=%d e=%d i=%d common=%d star=%s' % (d, e, i, nc, star), lambda a=(d, e, i, nc, star): sec5(*a)))
for (b, am, spec) in [(2, 'W', none_missing), (2, 'Jgood', none_missing), (3, 'W', miss_J_to_a), (3, 'Jbad', miss_Jbad),
                      (3, 'Jgood', none_missing), (4, 'Jbad', miss_Jbad), (7, 'Jbad', miss_Jbad), (7, 'W', miss_J_to_a),
                      (5, 'W', miss_q_poor), (5, 'Jgood', miss_W_to_P), (100, 'W', miss_J_to_a), (100, 'Jbad', miss_Jbad),
                      (126, 'W', miss_W_to_P), (3, 'W', miss_W_to_P)]:
    tests.append(('sec6 b=%d a=%s %s' % (b, am, spec.__name__), lambda a=(b, am, spec): sec6(*a)))

reps = int(sys.argv[2]) if len(sys.argv) > 2 else 2
allok = True
for name, f in tests:
    res = [f() for _ in range(reps)]
    ok = all(r[0] for r in res)
    allok &= ok
    print('%-45s edges=%d  %s' % (name, res[0][1], 'PASS' if ok else 'FAIL %s' % [r[0] for r in res]), flush=True)
print('ALL PASS' if allok else 'SOME FAIL')
