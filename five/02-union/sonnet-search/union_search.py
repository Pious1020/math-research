#!/usr/bin/env python3
"""Exact bitmask stress search: closed-neighborhood union families, n = 11..20.

Family F(G) = { N[S] : S subset of V }, N[S] = union of closed nbhds, N[empty] = empty set.
F is a SET of distinct subsets (primary convention).  Empty set counts in |F|.
For vertex v: cnt(v) = #{A in F : v in A}.   status: lt (2cnt<|F|), eq (2cnt==|F|), gt.
Only vertices lying in NONCLIQUE components are judged (clique components give exactly 1/2 trivially).
Components multiply: F(G1 + G2) = F(G1) x F(G2), so ratios are per component.
(Weighted-by-S convention is trivial: P(v in N[S]) = 1 - 2^-(deg+1) > 1/2 for non-isolated v.)

Graphs are lists N[i] = closed neighborhood bitmask.  Everything exact integer arithmetic.
Reproducible: every random graph seeded from  f"{seed}|{gen}|{n}|{idx}".
Usage: python3 union_search.py --seed 1 --budget 340 --out data
"""
import argparse, gzip, itertools, json, os, random, sys, time
from collections import Counter, defaultdict
import numpy as np

# ---------------------------------------------------------------- engine
def family_counts(N):
    """return (|F|, [cnt(v)]) exactly, via bitmap of all 2^n unions."""
    n = len(N)
    u = np.zeros(1 << n, dtype=np.uint32)
    for i in range(n):
        h = 1 << i
        np.bitwise_or(u[:h], np.uint32(N[i]), out=u[h:2 * h])
    seen = np.zeros(1 << n, dtype=np.int32)
    seen[u] = 1
    cnt = [0] * n
    cur = seen
    for v in range(n - 1, -1, -1):
        h = 1 << v
        cnt[v] = int(cur[h:2 * h].sum())
        cur = cur[:h] + cur[h:2 * h]
    return int(cur[0]), cnt

def family_brute(N):
    n = len(N)
    fam = {0}
    for S in range(1, 1 << n):
        a = 0
        for i in range(n):
            if S >> i & 1:
                a |= N[i]
        fam.add(a)
    return len(fam), [sum(1 for A in fam if A >> v & 1) for v in range(n)]

def components(N):
    n = len(N); left = (1 << n) - 1; comps = []
    while left:
        comp = left & -left; fr = comp
        while fr:
            b = fr & -fr; fr ^= b
            new = N[b.bit_length() - 1] & ~comp
            comp |= new; fr |= new
        comps.append(comp); left &= ~comp
    return comps

def nonclique_mask(N, comps=None):
    comps = comps or components(N)
    m = 0
    for c in comps:
        x = c
        while x:
            b = x & -x; x ^= b
            if N[b.bit_length() - 1] != c:
                m |= c; break
    return m

def bits(x):
    while x:
        b = x & -x; yield b.bit_length() - 1; x ^= b

def vfeatures(N, v):
    """structural features of vertex v (closed-nbhd masks)."""
    n = len(N); Nv = N[v]; ov = Nv & ~(1 << v)
    dom = strict = ctw = ftw = 0
    for w in range(n):
        if w == v: continue
        if Nv & ~N[w] == 0:
            dom = 1
            if N[w] != Nv: strict = 1
        if N[w] == Nv: ctw = 1
        if not (Nv >> w & 1) and (N[w] & ~(1 << w)) == ov: ftw = 1
    simp = int(all((N[w] & Nv) == Nv for w in bits(ov)))   # N[v] clique
    return dict(dom=dom, strict=strict, ctw=ctw, ftw=ftw, simp=simp, leaf=int(bin(ov).count("1") == 1))

def evaluate(N):
    """exact evaluation.  returns dict."""
    n = len(N)
    comps = components(N); nc = nonclique_mask(N, comps)
    total, cnt = family_counts(N)
    r = dict(n=n, ncomp=len(comps), total=total, cnt=cnt, nc=nc)
    vs = list(bits(nc))
    r["lt"] = [v for v in vs if 2 * cnt[v] < total]
    r["eq"] = [v for v in vs if 2 * cnt[v] == total]
    r["mincnt"] = min((cnt[v] for v in vs), default=None)
    r["meansum"] = sum(cnt[v] for v in vs)
    r["nnc"] = len(vs)
    return r

def edges_of(N):
    return [(i, j) for i in range(len(N)) for j in range(i + 1, len(N)) if N[i] >> j & 1]

def from_edges(n, E):
    N = [1 << i for i in range(n)]
    for a, b in E:
        if a != b: N[a] |= 1 << b; N[b] |= 1 << a
    return N

# ---------------------------------------------------------------- generators
def gnp(n, rng, d=None):
    d = d if d is not None else rng.uniform(1, 5)
    p = min(1, d / max(1, n - 1))
    return from_edges(n, [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < p])

def rtree_edges(n, rng, off=0):
    k = rng.choice([1, 2, 3, n])
    return [(off + i, off + rng.randrange(max(0, i - k), i)) for i in range(1, n)]

def g_gnp(n, rng): return gnp(n, rng)
def g_tree(n, rng): return from_edges(n, rtree_edges(n, rng))
def g_treeplus(n, rng):
    E = set(rtree_edges(n, rng))
    for _ in range(rng.randint(1, 4)):
        a, b = rng.sample(range(n), 2); E.add((min(a, b), max(a, b)))
    return from_edges(n, E)

def _part(k, rng):
    t = rng.choice(["indep", "clique", "sparse", "dense", "tree", "path", "star", "matching"])
    if t == "indep": E = []
    elif t == "clique": E = list(itertools.combinations(range(k), 2))
    elif t == "sparse": return gnp(k, rng, rng.uniform(0.5, 3)) if k > 1 else [1]
    elif t == "dense": return gnp(k, rng, rng.uniform(0.5, 0.9) * max(1, k - 1)) if k > 1 else [1]
    elif t == "tree": E = rtree_edges(k, rng)
    elif t == "path": E = [(i, i + 1) for i in range(k - 1)]
    elif t == "star": E = [(0, i) for i in range(1, k)]
    else: E = [(i, i + 1) for i in range(0, k - 1, 2)]
    return from_edges(k, E)

def compose(k):  # random composition of n into parts handled by caller
    pass

def _sizes(n, k, rng):
    cuts = sorted(rng.sample(range(1, n), k - 1))
    return [b - a for a, b in zip([0] + cuts, cuts + [n])]

def g_join(n, rng):
    k = min(n, rng.choice([2, 2, 3]))
    sizes = _sizes(n, k, rng); parts = [_part(s, rng) for s in sizes]
    E = []; off = 0; offs = []
    for s, P in zip(sizes, parts):
        offs.append(off)
        E += [(off + i, off + j) for (i, j) in edges_of(P)]
        off += s
    for (a, sa), (b, sb) in itertools.combinations(list(zip(offs, sizes)), 2):
        E += [(a + i, b + j) for i in range(sa) for j in range(sb)]
    return from_edges(n, E)

def _ops(N, n, rng, w=None):
    N = list(N)
    w = w or dict(pend=.2, iso=.05, univ=.08, ctwin=.25, ftwin=.25, rnd=.17)
    ops, wt = list(w), list(w.values())
    while len(N) < n:
        m = len(N); op = rng.choices(ops, wt)[0]; v = rng.randrange(m)
        nb = 0
        if op == "pend": nb = 1 << v
        elif op == "univ": nb = (1 << m) - 1
        elif op == "ctwin": nb = N[v]
        elif op == "ftwin": nb = N[v] & ~(1 << v)
        elif op == "rnd": nb = sum(1 << x for x in rng.sample(range(m), rng.randint(1, min(m, 3))))
        new = 1 << m
        for x in bits(nb):
            N[x] |= new
        N.append(nb | new)
    return N

def g_ops(n, rng):
    return _ops(gnp(rng.randint(2, 6), rng, rng.uniform(1, 3)), n, rng) if False else _ops(
        gnp(rng.randint(3, 6), rng, rng.uniform(1, 3)), n, rng)

def g_twins(n, rng):
    return _ops(gnp(rng.randint(3, 6), rng, rng.uniform(1, 3)), n, rng, dict(ctwin=.45, ftwin=.45, pend=.1))

def g_blowup(n, rng):
    k = min(n, rng.randint(3, 6)); B = gnp(k, rng, rng.uniform(1, 2.5))
    sizes = _sizes(n, k, rng)
    cl = [rng.random() < 0.5 for _ in range(k)]
    idx = []; off = 0
    for s in sizes: idx.append(list(range(off, off + s))); off += s
    E = []
    for a in range(k):
        if cl[a]: E += list(itertools.combinations(idx[a], 2))
        for b in range(a + 1, k):
            if B[a] >> b & 1: E += [(x, y) for x in idx[a] for y in idx[b]]
    return from_edges(n, E)

def g_split(n, rng):
    r = rng.randint(2, n - 1); q = rng.uniform(0.05, 0.6)
    E = list(itertools.combinations(range(r), 2)) + [(i, j) for i in range(r) for j in range(r, n) if rng.random() < q]
    return from_edges(n, E)

def g_threshold(n, rng):
    N = [1]
    for m in range(1, n):
        univ = rng.random() < 0.5; new = 1 << m
        if univ:
            for x in range(m): N[x] |= new
            N.append(((1 << m) - 1) | new)
        else: N.append(new)
    return N

def g_bip(n, rng):
    a = rng.randint(1, n - 1); p = rng.uniform(0.1, 0.5)
    return from_edges(n, [(i, j) for i in range(a) for j in range(a, n) if rng.random() < p])

def g_multipartite(n, rng):
    k = rng.randint(2, min(5, n)); sizes = _sizes(n, k, rng); part = []
    for i, s in enumerate(sizes): part += [i] * s
    return from_edges(n, [(i, j) for i in range(n) for j in range(i + 1, n) if part[i] != part[j]])

def g_struct(n, rng):
    t = rng.choice(["path", "cycle", "star", "dstar", "cater", "sun", "wheel", "ladder", "cliquepend", "spider"])
    E = []
    if t == "path": E = [(i, i + 1) for i in range(n - 1)]
    elif t == "cycle": E = [(i, (i + 1) % n) for i in range(n)]
    elif t == "star": E = [(0, i) for i in range(1, n)]
    elif t == "dstar":
        a = rng.randint(1, n - 3); E = [(0, 1)] + [(0, i) for i in range(2, 2 + a)] + [(1, i) for i in range(2 + a, n)]
    elif t == "cater":
        L = rng.randint(2, n - 1); E = [(i, i + 1) for i in range(L - 1)] + [(rng.randrange(L), i) for i in range(L, n)]
    elif t == "sun":
        k = n // 2; E = list(itertools.combinations(range(k), 2)) + [(i, k + i) for i in range(k) if k + i < n]
        E += [(k + i, (i + 1) % k) for i in range(k) if k + i < n]
    elif t == "wheel": E = [(0, i) for i in range(1, n)] + [(i, i % (n - 1) + 1) for i in range(1, n)]
    elif t == "ladder":
        k = n // 2; E = [(i, i + 1) for i in range(k - 1)] + [(k + i, k + i + 1) for i in range(k - 1)] + [(i, k + i) for i in range(k)]
        E += [(n - 1, 0)] if n % 2 else []
    elif t == "cliquepend":
        k = rng.randint(2, n - 1); E = list(itertools.combinations(range(k), 2)) + [(rng.randrange(k), i) for i in range(k, n)]
    else:  # spider
        E = []; cur = 1
        while cur < n:
            L = min(rng.randint(1, 4), n - cur); prev = 0
            for _ in range(L): E.append((prev, cur)); prev = cur; cur += 1
    return from_edges(n, E)

def g_disjoint(n, rng):
    k = min(n, rng.choice([2, 2, 3])); sizes = _sizes(n, k, rng); E = []; off = 0
    for s in sizes:
        t = rng.choice(["tree", "gnp", "clique", "star", "ops"])
        if t == "tree": P = from_edges(s, rtree_edges(s, rng))
        elif t == "gnp": P = gnp(s, rng, 2.5)
        elif t == "clique": P = from_edges(s, list(itertools.combinations(range(s), 2)))
        elif t == "star": P = from_edges(s, [(0, i) for i in range(1, s)])
        else: P = _ops([1], s, rng) if s > 1 else [1]
        E += [(off + i, off + j) for (i, j) in edges_of(P)]; off += s
    return from_edges(n, E)

GENS = dict(gnp=g_gnp, tree=g_tree, treeplus=g_treeplus, join=g_join, ops=g_ops, twins=g_twins,
            blowup=g_blowup, split=g_split, threshold=g_threshold, bip=g_bip,
            multipart=g_multipartite, struct=g_struct, disjoint=g_disjoint)

def make(gen, n, seed, idx):
    rng = random.Random(f"{seed}|{gen}|{n}|{idx}")
    return GENS[gen](n, rng)

# ---------------------------------------------------------------- recording
class Rec:
    def __init__(self, out, seed):
        self.out = out; self.seed = seed
        self.glog = gzip.open(os.path.join(out, "graphs.jsonl.gz"), "wt")
        self.lt = open(os.path.join(out, "hits_lt_half.jsonl"), "w")
        self.eqs = open(os.path.join(out, "hits_eq_half_sample.jsonl"), "w")
        self.nlt = 0; self.neq_s = Counter()
        self.sig = {"lt": Counter(), "eq": Counter(), "gt": Counter()}
        self.cells = defaultdict(lambda: Counter())     # (gen,n)->counters
        self.closest_above = {}                          # n -> (num,den,id)
        self.minratio = {}                               # n -> (cnt,total,id)
        self.ngraph = 0; self.nvert = Counter()

    def add(self, tag, gen, n, idx, N, r, kind="rand"):
        self.ngraph += 1
        gid = f"{kind}:{gen}:{n}:{idx}"
        total, cnt = r["total"], r["cnt"]
        c = self.cells[(gen, n)]
        c["graphs"] += 1; c["lt_graphs"] += bool(r["lt"]); c["eq_graphs"] += bool(r["eq"])
        c["lt_vertices"] += len(r["lt"]); c["eq_vertices"] += len(r["eq"]); c["nc_vertices"] += r["nnc"]
        c["disconnected"] += r["ncomp"] > 1
        rec = dict(id=gid, n=n, gen=gen, N=N, total=total, mincnt=r["mincnt"], nlt=len(r["lt"]), neq=len(r["eq"]),
                   ncomp=r["ncomp"], nnc=r["nnc"])
        self.glog.write(json.dumps(rec) + "\n")
        if r["nnc"] == 0: return
        # closest approach from above / lowest ratio
        gt = [cnt[v] for v in bits(r["nc"]) if 2 * cnt[v] > total]
        if gt:
            g = min(gt, key=lambda c_: c_ / total)
            old = self.closest_above.get(n)
            if old is None or g * old[1] < old[0] * total:
                self.closest_above[n] = (g, total, gid)
        old = self.minratio.get(n)
        if old is None or r["mincnt"] * old[1] < old[0] * total:
            self.minratio[n] = (r["mincnt"], total, gid)
        # per-vertex signatures (feature table)
        for v in bits(r["nc"]):
            cl = "lt" if 2 * cnt[v] < total else ("eq" if 2 * cnt[v] == total else "gt")
            f = vfeatures(N, v)
            key = ",".join(f"{k}{f[k]}" for k in ("dom", "strict", "ctw", "ftw", "simp", "leaf"))
            self.sig[cl][key] += 1; self.nvert[cl] += 1
        if r["lt"] and self.nlt < 2000:
            self.nlt += 1
            self.lt.write(json.dumps(dict(rec, lt=r["lt"], cnt=cnt)) + "\n"); self.lt.flush()
        if r["eq"] and self.neq_s[(gen, n)] < 3:
            self.neq_s[(gen, n)] += 1
            self.eqs.write(json.dumps(dict(rec, eq=r["eq"], cnt=cnt)) + "\n")

    def close(self):
        for f in (self.glog, self.lt, self.eqs): f.close()

# ---------------------------------------------------------------- phases
def selftest(rec_dir, rng_seed):
    """engine vs brute force; closed-twin invariance; disjoint-union product property."""
    rng = random.Random(rng_seed); res = {}
    bad = 0; k = 0
    for gen in GENS:
        for n in (5, 7, 9):
            for idx in range(6):
                N = make(gen, n, rng_seed, idx)
                if family_counts(N) != family_brute(N): bad += 1
                k += 1
    res["engine_vs_brute"] = dict(tested=k, mismatches=bad)
    bad = 0; k = 0
    for idx in range(60):
        n = rng.randint(4, 9); N = gnp(n, rng, 2.5); v = rng.randrange(n)
        N2 = _ops_twin(N, v)
        t1, c1 = family_counts(N); t2, c2 = family_counts(N2)
        ok = (t1 == t2) and c2[:n] == c1 and c2[n] == c1[v]
        bad += not ok; k += 1
    res["closed_twin_invariance"] = dict(tested=k, failures=bad)
    bad = 0; k = 0
    for idx in range(40):
        a = rng.randint(2, 5); b = rng.randint(2, 5)
        A = gnp(a, rng, 2); B = gnp(b, rng, 2)
        N = A + [x << a for x in B]
        ta, ca = family_counts(A); tb, cb = family_counts(B); t, c = family_counts(N)
        ok = t == ta * tb and all(c[i] * ta == ca[i] * t for i in range(a)) and all(c[a + j] * tb == cb[j] * t for j in range(b))
        bad += not ok; k += 1
    res["disjoint_product"] = dict(tested=k, failures=bad)
    return res

def _ops_twin(N, v):
    N = list(N); m = len(N); new = 1 << m
    for x in bits(N[v]): N[x] |= new
    N.append(N[v] | new)
    return N

def exhaustive_small(rec, nmax=6):
    """all labelled graphs n<=nmax, nonclique vertices: lowest-ratio, eq-half minimal examples."""
    out = dict(per_n={})
    for n in range(2, nmax + 1):
        pairs = list(itertools.combinations(range(n), 2)); lt = eq = gt_min = 0; best = None; seen_iso = set()
        eqex = None; nonclique_graphs = 0
        for mask in range(1 << len(pairs)):
            N = from_edges(n, [p for i, p in enumerate(pairs) if mask >> i & 1])
            r = evaluate(N)
            if r["nnc"] == 0: continue
            nonclique_graphs += 1
            lt += bool(r["lt"]); eq += bool(r["eq"])
            if r["eq"] and eqex is None and r["ncomp"] == 1: eqex = N
        out["per_n"][n] = dict(labelled_graphs_with_nonclique=nonclique_graphs, with_lt=lt, with_eq=eq, first_connected_eq_example=eqex)
    return out

def phase_random(rec, seed, deadline, max_graphs, nlist=range(11, 21)):
    gens = list(GENS); stride = {n: max(1, round(2 ** ((n - 11) / 2))) for n in nlist}
    count = 0; r = 0
    while True:
        for n in nlist:
            if r % stride[n]: continue
            for g in gens:
                if time.monotonic() > deadline or (max_graphs and count >= max_graphs): return count
                N = make(g, n, seed, r)
                res = evaluate(N); rec.add("rand", g, n, r, N, res)
                count += 1
        r += 1

def hill(n, seed, run, steps, deadline, rec):
    rng = random.Random(f"{seed}|hill|{n}|{run}")
    start = rng.choice(["gnp", "tree", "treeplus", "ops", "twins", "split", "join"])
    N = make(start, n, seed, 10 ** 6 + run)
    def sc(N):
        r = evaluate(N)
        if r["nnc"] == 0: return None, r
        return (r["mincnt"] / r["total"], r["meansum"] / (r["total"] * r["nnc"])), r
    cur, r = sc(N)
    if cur is None: return None
    best = (r["mincnt"], r["total"]); bestN = list(N); done = 0
    for s in range(steps):
        if time.monotonic() > deadline: break
        M = list(N); mv = rng.random()
        if mv < 0.6:
            k = rng.choice([1, 1, 1, 2, 3])
            for _ in range(k):
                a, b = rng.sample(range(n), 2); M[a] ^= 1 << b; M[b] ^= 1 << a
        elif mv < 0.8:   # make a a closed twin of b
            a, b = rng.sample(range(n), 2); ob = M[b]
            for x in range(n):
                if x != a: M[x] &= ~(1 << a)
            M[a] = (ob | (1 << a)) & ~(0)
            for x in bits(M[a] & ~(1 << a)):
                M[x] |= 1 << a
            M[b] |= 1 << a; M[a] |= 1 << b
        else:            # random vertex: re-randomise its neighbourhood sparsely
            a = rng.randrange(n)
            for x in range(n):
                if x != a: M[x] &= ~(1 << a)
            M[a] = 1 << a
            for x in rng.sample([y for y in range(n) if y != a], rng.randint(1, 3)):
                M[a] |= 1 << x; M[x] |= 1 << a
        new, r2 = sc(M); done += 1
        if new is not None and new <= cur:
            N, cur, r = M, new, r2
            if r["mincnt"] * best[1] < best[0] * r["total"]:
                best = (r["mincnt"], r["total"]); bestN = list(N)
    rr = evaluate(bestN)
    rec.add("hill", f"hill-{start}", n, run, bestN, rr, kind="hill")
    return dict(n=n, run=run, start=start, steps=done, best_mincnt=best[0], best_total=best[1],
                best_ratio=best[0] / best[1], N=bestN, lt=len(rr["lt"]), eq=len(rr["eq"]))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--budget", type=float, default=340.0, help="total wall seconds")
    ap.add_argument("--out", default="data")
    ap.add_argument("--max-graphs", type=int, default=0, help="deterministic cap for random phase (0=time only)")
    ap.add_argument("--hill-runs", type=int, default=0, help="deterministic number of hill runs (0=time only)")
    ap.add_argument("--hill-steps", type=int, default=1500)
    a = ap.parse_args()
    t0 = time.monotonic(); os.makedirs(a.out, exist_ok=True)
    rec = Rec(a.out, a.seed); summ = dict(seed=a.seed, budget=a.budget, args=vars(a))
    summ["selftest"] = selftest(a.out, a.seed); print("selftest", summ["selftest"], flush=True)
    summ["exhaustive_small"] = exhaustive_small(rec, 6); print("exhaustive", {k: (v["with_lt"], v["with_eq"]) for k, v in summ["exhaustive_small"]["per_n"].items()}, flush=True)
    t1 = time.monotonic()
    remain = a.budget - (t1 - t0) - 12
    d_rand = t1 + (0.6 * remain if not a.max_graphs else 1e9)
    summ["random_graphs"] = phase_random(rec, a.seed, d_rand, a.max_graphs)
    print("random phase graphs", summ["random_graphs"], "t=%.0fs" % (time.monotonic() - t0), flush=True)
    d_end = t0 + a.budget - 10
    runs = []; run = 0; ns = [11, 12, 13, 14, 15, 16]
    while time.monotonic() < d_end or (a.hill_runs and run < a.hill_runs):
        if a.hill_runs and run >= a.hill_runs: break
        n = ns[run % len(ns)]
        r = hill(n, a.seed, run, a.hill_steps if n <= 14 else a.hill_steps // 2, d_end if not a.hill_runs else 1e18, rec)
        if r: runs.append(r)
        run += 1
    summ["hill_runs"] = [{k: v for k, v in r.items() if k != "N"} for r in runs]
    summ["hill_best_by_n"] = {}
    for r in runs:
        b = summ["hill_best_by_n"].get(r["n"])
        if b is None or r["best_ratio"] < b["best_ratio"]: summ["hill_best_by_n"][r["n"]] = r
    print("hill runs", len(runs), {n: (b["best_mincnt"], b["best_total"]) for n, b in summ["hill_best_by_n"].items()}, flush=True)
    summ["graphs_evaluated"] = rec.ngraph
    summ["lt_half_graphs_recorded"] = rec.nlt
    summ["vertex_class_counts"] = dict(rec.nvert)
    summ["signatures_keys"] = "dom strict ctw ftw simp leaf  (dom=N[v]<=N[w] some w!=v; strict=N[v]<N[w]; ctw=closed twin; ftw=open twin nonadjacent; simp=N[v] clique; leaf)"
    summ["signatures"] = {k: dict(c.most_common()) for k, c in rec.sig.items()}
    summ["cells"] = {f"{g}|{n}": dict(c) for (g, n), c in sorted(rec.cells.items())}
    summ["closest_above_half"] = {n: dict(cnt=c, total=t, ratio=c / t, id=i) for n, (c, t, i) in sorted(rec.closest_above.items())}
    summ["min_ratio_by_n"] = {n: dict(cnt=c, total=t, ratio=c / t, id=i) for n, (c, t, i) in sorted(rec.minratio.items())}
    summ["elapsed_s"] = time.monotonic() - t0
    rec.close()
    with open(os.path.join(a.out, f"summary-seed{a.seed}.json"), "w") as f: json.dump(summ, f, indent=1, default=str)
    print("done %.0fs graphs=%d" % (summ["elapsed_s"], rec.ngraph))

if __name__ == "__main__":
    main()
