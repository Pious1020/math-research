#!/usr/bin/env python3
"""Conjecture 2, maximal-independent-set reading, Phase 1 exploration.

Family: F(G) = { union of a nonempty subcollection of MIS(G) }.
Two normalisations are reported separately:
  * "noE"  : F without the empty set (empty union not allowed)
  * "withE": F u {emptyset} (empty union allowed / empty set counted)
Frankl-type claim: some vertex lies in >= 1/2 of the members.
withE is the stricter of the two (same numerator, denominator +1).

Contrast reading "all independent sets as generators": singletons are
independent, so the generated family is every nonempty subset of V
(plus emptyset if the empty independent set / empty union is counted);
each vertex has frequency 2^(n-1). Ratio = 2^(n-1)/(2^n-1) (noE) or exactly
1/2 (withE), for every graph. That case is checked too (sanity).
"""
import sys, time, json, random, subprocess
from collections import Counter, defaultdict
import numpy as np

GENG = "/tmp/five-deps-20261219/nauty2_9_3/geng"

# ---------------- graph utilities ----------------
def parse_g6(s):
    s = s.strip()
    data = [ord(c) - 63 for c in s]
    n = data[0]; bits = []
    for d in data[1:]:
        for k in range(5, -1, -1):
            bits.append((d >> k) & 1)
    adj = [0] * n; t = 0
    for j in range(1, n):
        for i in range(j):
            if bits[t]:
                adj[i] |= 1 << j; adj[j] |= 1 << i
            t += 1
    return n, adj

def maximal_independent_sets(n, adj):
    """Bron-Kerbosch with pivot on the complement graph."""
    full = (1 << n) - 1
    nbr = [(~adj[v]) & full & ~(1 << v) for v in range(n)]  # complement nbrs
    out = []
    def bk(R, P, X):
        if not P and not X:
            out.append(R); return
        PX = P | X
        # pivot: maximise |P & nbr[u]|
        u = max((v for v in range(n) if PX >> v & 1), key=lambda v: bin(P & nbr[v]).count("1"))
        cand = P & ~nbr[u]
        while cand:
            v = (cand & -cand).bit_length() - 1
            cand &= cand - 1
            bk(R | 1 << v, P & nbr[v], X & nbr[v])
            P &= ~(1 << v); X |= 1 << v
    if n == 0:
        return [0]
    bk(0, full, 0)
    return out

def closure(gens):
    """All unions of subcollections (incl. empty -> 0). Returns sorted np array."""
    S = np.array([0], dtype=np.int64)
    for g in gens:
        S = np.union1d(S, S | g)
    return S

def freqs(S, n):
    return np.array([int(((S >> v) & 1).sum()) for v in range(n)], dtype=np.int64)

def analyse(n, adj):
    mis = maximal_independent_sets(n, adj)
    S = closure(mis)
    fsize_noE = len(S) - 1         # 0 is present only as the empty union
    f = freqs(S, n)
    mx = int(f.max()) if n else 0
    deg = [bin(a).count("1") for a in adj]
    inc = [sum(1 for M in mis if M >> v & 1) for v in range(n)]  # MIS incidence
    return dict(n=n, m=sum(deg) // 2, nmis=len(mis), F=fsize_noE, f=f.tolist(),
                maxf=mx, r_noE=mx / fsize_noE, r_withE=mx / (fsize_noE + 1),
                deg=deg, inc=inc, mis=mis, alpha=max(bin(M).count("1") for M in mis),
                minmis=min(bin(M).count("1") for M in mis))

def redundancy_check(mis):
    """Number of MIS that equal the union of the other MIS contained in them.
    Theory: always 0 (a MIS strictly inside another MIS is impossible)."""
    bad = 0
    for A in mis:
        u = 0
        for B in mis:
            if B != A and (B & ~A) == 0:
                u |= B
        if u == A:
            bad += 1
    return bad

def all_is_reading(n, adj):
    """Generators = all nonempty independent sets (brute force for small n)."""
    gens = [s for s in range(1, 1 << n)
            if all(not (adj[v] & s) for v in range(n) if s >> v & 1)]
    S = closure(gens)
    f = freqs(S, n)
    return len(S) - 1, int(f.max()), len(gens)

# ---------------- exhaustive n<=8 ----------------
def exhaustive(nmax, log):
    summary = {}
    worst = {}
    for n in range(1, nmax + 1):
        t0 = time.time()
        lines = subprocess.run([GENG, "-q", str(n)], capture_output=True, text=True).stdout.split()
        stats = Counter(); hist_withE = Counter(); worst_list = []
        pattern = Counter()
        tight_withE = []
        minr = (9, 9)
        for g6 in lines:
            _, adj = parse_g6(g6)
            a = analyse(n, adj)
            stats["graphs"] += 1
            if redundancy_check(a["mis"]):
                stats["redundant_MIS_found"] += 1
            if a["r_noE"] < 0.5: stats["fail_noE"] += 1
            if a["r_withE"] < 0.5: stats["fail_withE"] += 1
            if a["r_withE"] == 0.5:
                stats["tight_withE"] += 1
                tight_withE.append(g6)
            f = a["f"]; mx = a["maxf"]
            argmax = [v for v in range(n) if f[v] == mx]
            mindeg = min(a["deg"]); maxinc = max(a["inc"])
            pattern["argmax_has_min_degree"] += any(a["deg"][v] == mindeg for v in argmax)
            pattern["argmax_has_max_MISinc"] += any(a["inc"][v] == maxinc for v in argmax)
            # is the max-MIS-incidence vertex always >= 1/2 (withE)?
            vinc = [v for v in range(n) if a["inc"][v] == maxinc]
            pattern["some_maxinc_vertex_abundant_withE"] += any(2 * f[v] >= a["F"] + 1 for v in vinc)
            vmd = [v for v in range(n) if a["deg"][v] == mindeg]
            pattern["some_mindeg_vertex_abundant_withE"] += any(2 * f[v] >= a["F"] + 1 for v in vmd)
            pattern["ALL_mindeg_vertices_abundant_withE"] += all(2 * f[v] >= a["F"] + 1 for v in vmd)
            nab = sum(1 for v in range(n) if 2 * f[v] >= a["F"] + 1)
            pattern[f"num_abundant_withE={nab}"] += 0  # placeholder key
            stats["sum_num_abundant_withE"] += nab
            if nab == 1: stats["unique_abundant_withE"] += 1
            # frequency vs MIS incidence monotone?  f[u]>f[v] implies inc[u]>=inc[v]?
            mono = all(not (f[u] > f[v] and a["inc"][u] < a["inc"][v]) for u in range(n) for v in range(n))
            pattern["freq_order_consistent_with_MISinc"] += mono
            pattern["min_MIS_size<=2"] += (a["minmis"] <= 2)
            hist_withE[round(a["r_withE"], 3)] += 1
            key = (a["r_withE"], a["r_noE"])
            worst_list.append((a["r_withE"], g6, a["nmis"], a["F"], a["maxf"], a["m"]))
            # all independent sets reading (brute force)
            if n <= 8:
                Fa, mxa, ngen = all_is_reading(n, adj)
                if Fa != (1 << n) - 1 or mxa != 1 << (n - 1):
                    stats["allIS_unexpected"] += 1
                stats["allIS_redundant_generators"] += ngen - n
        worst_list.sort()
        nonfull = [w for w in worst_list if w[0] > 0.5]
        summary[n] = dict(stats=dict(stats), pattern={k: v for k, v in pattern.items() if v},
                          worst5=worst_list[:5],
                          worst_nontight5=nonfull[:5],
                          tight_withE_examples=tight_withE[:12], n_tight=len(tight_withE),
                          secs=round(time.time() - t0, 2))
        log(f"n={n}: {json.dumps(summary[n], default=str)}")
    return summary

# ---------------- sampling n>=9 ----------------
def rand_graph(n, p, rng):
    adj = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < p:
                adj[i] |= 1 << j; adj[j] |= 1 << i
    return adj

def to_g6(n, adj):
    bits = []
    for j in range(1, n):
        for i in range(j):
            bits.append(adj[i] >> j & 1)
    while len(bits) % 6: bits.append(0)
    s = chr(n + 63)
    for k in range(0, len(bits), 6):
        v = 0
        for b in bits[k:k + 6]: v = 2 * v + b
        s += chr(v + 63)
    return s

def structured(n):
    fam = {}
    full = (1 << n) - 1
    def mk(edges):
        adj = [0] * n
        for i, j in edges:
            adj[i] |= 1 << j; adj[j] |= 1 << i
        return adj
    fam["path"] = mk([(i, i + 1) for i in range(n - 1)])
    fam["cycle"] = mk([(i, (i + 1) % n) for i in range(n)])
    cyc = fam["cycle"]
    fam["co-cycle"] = [(~cyc[v]) & full & ~(1 << v) for v in range(n)]
    fam["complete"] = mk([(i, j) for i in range(n) for j in range(i + 1, n)])
    fam["empty"] = [0] * n
    fam["star"] = mk([(0, i) for i in range(1, n)])
    if n % 2 == 0:
        fam["cocktail"] = mk([(i, j) for i in range(n) for j in range(i + 1, n) if j != i + n // 2])
        fam["matching"] = mk([(i, i + n // 2) for i in range(n // 2)])
    if n % 3 == 0:
        fam["disjoint_triangles"] = mk([(3 * k + a, 3 * k + b) for k in range(n // 3) for a, b in ((0, 1), (1, 2), (0, 2))])
        fam["K_{3,3,..}"] = mk([(i, j) for i in range(n) for j in range(i + 1, n) if i % (n // 3) != j % (n // 3)])
    h = n // 2
    fam["K_{h,n-h}"] = mk([(i, j) for i in range(h) for j in range(h, n)])
    fam["crown/K_{h,h}-matching"] = mk([(i, h + j) for i in range(h) for j in range(h) if i != j]) if n % 2 == 0 else fam["path"]
    fam["wheel"] = mk([(0, i) for i in range(1, n)] + [(i, i % (n - 1) + 1) for i in range(1, n)])
    return fam

def local_search(n, rng, deadline, steps):
    """Hill-climb on edge flips minimising r_withE (look for bottlenecks)."""
    adj = rand_graph(n, rng.choice([0.2, 0.35, 0.5, 0.65, 0.8]), rng)
    cur = analyse(n, adj); best = cur; bestadj = adj[:]
    for _ in range(steps):
        if time.time() > deadline: break
        i, j = rng.sample(range(n), 2)
        adj[i] ^= 1 << j; adj[j] ^= 1 << i
        a = analyse(n, adj)
        if a["r_withE"] <= cur["r_withE"] or rng.random() < 0.03:
            cur = a
            if a["r_withE"] < best["r_withE"] or (a["r_withE"] == best["r_withE"] and a["F"] > best["F"]):
                best = a; bestadj = adj[:]
        else:
            adj[i] ^= 1 << j; adj[j] ^= 1 << i
    return best, bestadj

def main():
    out = open(sys.argv[1] if len(sys.argv) > 1 else "results.log", "w")
    def log(s):
        print(s); out.write(s + "\n"); out.flush()
    T0 = time.time()
    summ = exhaustive(8, log)
    log(f"exhaustive done in {time.time()-T0:.1f}s")

    rng = random.Random(20261219)
    # structured families
    for n in range(9, 17):
        for name, adj in structured(n).items():
            a = analyse(n, adj)
            log(f"struct n={n} {name:24s} nmis={a['nmis']:5d} |F|={a['F']:6d} maxf={a['maxf']:6d} "
                f"r_noE={a['r_noE']:.4f} r_withE={a['r_withE']:.4f}")
    # random sampling
    budget_end = T0 + 420
    rs = defaultdict(lambda: [0, 9.0, None, 0, 0])  # count, min r_withE, g6, fails_withE, fails_noE
    while time.time() < T0 + 240:
        n = rng.randint(9, 16)
        p = rng.random()
        adj = rand_graph(n, p, rng)
        a = analyse(n, adj)
        r = rs[n]; r[0] += 1
        r[3] += a["r_withE"] < 0.5; r[4] += a["r_noE"] < 0.5
        if a["r_withE"] < r[1]:
            r[1] = a["r_withE"]; r[2] = (to_g6(n, adj), a["nmis"], a["F"], a["maxf"])
    for n in sorted(rs):
        log(f"random n={n}: samples={rs[n][0]} fails_withE={rs[n][3]} fails_noE={rs[n][4]} "
            f"min r_withE={rs[n][1]:.5f} at {rs[n][2]}")
    # hill climbing for bottlenecks (excluding trivially tight graphs? report all)
    hc = defaultdict(list)
    while time.time() < budget_end:
        n = rng.randint(9, 14)
        best, adj = local_search(n, rng, budget_end, 400)
        hc[n].append((best["r_withE"], best["r_noE"], to_g6(n, adj), best["nmis"], best["F"], best["maxf"]))
    for n in sorted(hc):
        hc[n].sort()
        log(f"hillclimb n={n}: runs={len(hc[n])} best={hc[n][:3]}")
    log(f"total {time.time()-T0:.1f}s")

if __name__ == "__main__":
    main()
