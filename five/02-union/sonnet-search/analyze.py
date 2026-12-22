#!/usr/bin/env python3
"""Phase-1 follow-up (short, ~60 s): test structural hypotheses H1-H3 from the main run.
  H1  v in nonclique component:  cnt(v)/|F| == 1/2  iff  v simplicial (N[v] clique);  otherwise > 1/2.
  H2  for non-simplicial v in nonclique comp: 2*cnt - |F| >= 2 (gap never 1/|F|-scale smaller than 2 elements);
      |F| is even whenever some simplicial nonclique vertex exists.
  H3  adversarial: hill-climb to MINIMISE 2cnt-|F| over non-simplicial vertices only (masking the trivial 1/2 hits).
Usage: python3 analyze.py --seed 1 --data data --time 45
"""
import argparse, gzip, json, random, time
from collections import Counter
import union_search as U

def simplicial(N, v):
    ov = N[v]
    return all((N[w] & ov) == ov for w in U.bits(ov & ~(1 << v)))

def check(N):
    r = U.evaluate(N); T = r["total"]; c = r["cnt"]; bad = []; mingap = None
    for v in U.bits(r["nc"]):
        s = simplicial(N, v); g = 2 * c[v] - T
        if s and g != 0: bad.append(("simp_not_half", v, g))
        if not s:
            if g <= 0: bad.append(("nonsimp_le_half", v, g))
            mingap = g if mingap is None else min(mingap, g)
    simp_exists = any(simplicial(N, v) for v in U.bits(r["nc"]))
    if simp_exists and T % 2: bad.append(("odd_total_with_simplicial", None, T))
    return bad, mingap, r

def hill_nonsimp(n, seed, run, steps, deadline):
    rng = random.Random(f"{seed}|adv|{n}|{run}")
    N = U.make(rng.choice(["gnp", "treeplus", "ops", "twins", "join", "multipart", "bip"]), n, seed, 5 * 10 ** 6 + run)
    def sc(N):
        r = U.evaluate(N); vs = [v for v in U.bits(r["nc"]) if not simplicial(N, v)]
        if not vs: return None
        g = min(2 * r["cnt"][v] - r["total"] for v in vs)
        return (g / r["total"], g)
    cur = sc(N)
    if cur is None: return None
    best = (cur, list(N))
    for _ in range(steps):
        if time.monotonic() > deadline: break
        M = list(N)
        for _ in range(rng.choice([1, 1, 2])):
            a, b = rng.sample(range(n), 2); M[a] ^= 1 << b; M[b] ^= 1 << a
        s = sc(M)
        if s is not None and s <= cur:
            N, cur = M, s
            if s < best[0]: best = (s, list(N))
    return best

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--data", default="data"); ap.add_argument("--time", type=float, default=45)
    a = ap.parse_args(); t0 = time.monotonic(); out = {}
    # H1/H2 re-check on every 25th logged graph (independent recompute from stored masks)
    tested = 0; bads = []; gapdist = Counter(); mg_by_n = {}
    with gzip.open(f"{a.data}/graphs.jsonl.gz", "rt") as f:
        for i, line in enumerate(f):
            if i % 25 or time.monotonic() - t0 > a.time * 0.5: continue
            d = json.loads(line)
            if d["n"] < 11: continue
            b, mg, r = check(d["N"]); tested += 1
            if b: bads.append((d["id"], b[:3]))
            if mg is not None:
                gapdist[min(mg, 20)] += 1
                if d["n"] not in mg_by_n or mg < mg_by_n[d["n"]][0]: mg_by_n[d["n"]] = (mg, d["id"], r["total"])
    out["H1H2_recheck"] = dict(graphs_tested=tested, violations=len(bads), first_violations=bads[:5],
                               min_nonsimplicial_gap_hist_capped20=dict(sorted(gapdist.items())),
                               min_gap_by_n={n: dict(gap=g, id=i, total=t) for n, (g, i, t) in sorted(mg_by_n.items())})
    # also small n: random n=7..10 sample (independent of main-run generators' n range)
    sm = 0; sb = []
    for n in (7, 8, 9, 10):
        for g in U.GENS:
            for idx in range(300):
                N = U.make(g, n, a.seed + 77, idx); b, _, _ = check(N); sm += 1
                if b: sb.append((g, n, idx, b[:2]))
    out["H1H2_small_n7_10"] = dict(graphs_tested=sm, violations=len(sb), first=sb[:5])
    # H3 adversarial
    deadline = t0 + a.time; best = {}; run = 0
    while time.monotonic() < deadline:
        n = [11, 12, 13, 14, 15][run % 5]
        r = hill_nonsimp(n, a.seed, run, 800, deadline); run += 1
        if r and (n not in best or r[0] < best[n][0]): best[n] = r
    out["H3_adversarial_nonsimplicial"] = {n: dict(min_gap=b[0][1], gap_over_total=b[0][0], N=b[1]) for n, b in sorted(best.items())}
    out["runs"] = run
    json.dump(out, open(f"{a.data}/analysis-seed{a.seed}.json", "w"), indent=1)
    print(json.dumps({k: (v if k != "H3_adversarial_nonsimplicial" else {n: (x["min_gap"], x["gap_over_total"]) for n, x in v.items()}) for k, v in out.items()}, indent=1, default=str))

if __name__ == "__main__":
    main()
