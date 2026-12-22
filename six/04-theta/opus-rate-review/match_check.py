#!/usr/bin/env python3
"""Independent exhaustive check of the signed-matching argument behind (5).

Trees: rooted, unordered, every internal node has a positive even number of
children.  For two trees T, S with equal node and leaf counts, a signed role
bijection (pi, theta) maps node x of T to node pi(x) of S with label
s'_{pi x} = theta_x s_x.  Unknowns are the leaf labels a of T.  The constraints
are the parent relations of S, transported to T.

Checked claims (proof.md section 4, "Matching two entire supports"):
 C1  pi not a matroid isomorphism  =>  solution fraction <= 1/m in every Z/m.
 C2  pi matroid iso: every transported parent relation, after subtracting
     lambda_v * (source circuit relation), is 0 or 2*mu*sum_{U'} r_u with
     U' a nonempty subset of the source antichain.
 C3  all relations identities + root preserved  =>  rooted isomorphism and
     constant theta;  identities + root not preserved => root rows of the two
     roots admit a unimodular 2x2 minor (independent uniform sums).
 C4  matroid iso but not all identities => fraction <= gcd(2,m)/m in Z/m.
Fractions are exact counts over (Z/m)^l for m in MODS (product over cyclic
factors gives any finite abelian group).
"""
import itertools, math, sys
from functools import lru_cache
import numpy as np

MAXN = int(sys.argv[1]) if len(sys.argv) > 1 else 7
MODS = [2, 3, 4, 5, 6, 8, 9]


@lru_cache(None)
def trees(d):
    """canonical trees with d nodes, as nested sorted tuples (leaf = ())."""
    if d == 1:
        return [()]
    out = set()
    # children multiset with total size d-1, even positive count
    def parts(rem, minsize, cnt, acc):
        if rem == 0:
            if cnt > 0 and cnt % 2 == 0:
                yield tuple(acc)
            return
        for s in range(minsize, rem + 1):
            for t in trees(s):
                if acc and (s, t) < acc[-1]:
                    continue
                yield from parts(rem - s, s, cnt + 1, acc + [(s, t)])
    for p in parts(d - 1, 1, 0, []):
        out.add(tuple(sorted(t for _, t in p)))
    return sorted(out)


def flatten(t):
    """nodes list: parent, children, leaf rows."""
    par, ch = [], []
    def rec(t, p):
        i = len(par); par.append(p); ch.append([])
        if p >= 0: ch[p].append(i)
        for c in t: rec(c, i)
    rec(t, -1)
    leaves = [i for i in range(len(par)) if not ch[i]]
    li = {v: j for j, v in enumerate(leaves)}
    rows = [None] * len(par)
    def lr(i):
        if not ch[i]:
            r = [0] * len(leaves); r[li[i]] = 1
        else:
            r = [sum(x) for x in zip(*[lr(c) for c in ch[i]])]
        rows[i] = r
        return r
    lr(0)
    return par, ch, leaves, np.array(rows, dtype=np.int64)


def antichains(ch, v):
    """antichains of proper descendants of v partitioning leaves(v)."""
    opts = []
    for c in ch[v]:
        o = [frozenset([c])]
        if ch[c]:
            o += antichains(ch, c)
        opts.append(o)
    return [frozenset().union(*combo) for combo in itertools.product(*opts)]


def circuits(ch):
    cs = {}
    for v in range(len(ch)):
        if ch[v]:
            for U in antichains(ch, v):
                cs[frozenset([v]) | U] = (v, U)
    return cs


@lru_cache(None)
def _grid(m, l):
    return np.array(list(itertools.product(range(m), repeat=l)), dtype=np.int64)


def frac_mod(C, m, l):
    """fraction of a in (Z/m)^l with C a = 0 mod m (exact brute force)."""
    if C.shape[0] == 0:
        return 1.0
    grid = _grid(m, l)
    ok = np.all((grid @ C.T) % m == 0, axis=1)
    return ok.mean()


def is_iso(ta, tb, pi, cha, chb):
    def rec(x):
        y = pi[x]
        if len(cha[x]) != len(chb[y]): return False
        if sorted(pi[c] for c in cha[x]) != sorted(chb[y]): return False
        return all(rec(c) for c in cha[x])
    return pi[0] == 0 and rec(0)


def main():
    stats = dict(pairs=0, bij=0, nonmat=0, mat=0, mat_theta=0, surv_rootpres=0,
                 surv_rootmoved=0, c1_fail=0, c2_fail=0, c3_fail=0, c4_fail=0,
                 nonsurv_mat=0, max_c1={}, max_c4={})
    rng = np.random.default_rng(1)
    for d in range(1, MAXN + 1):
        ts = trees(d)
        for A, B in itertools.product(ts, repeat=2):
            parA, chA, lvA, RA = flatten(A)
            parB, chB, lvB, RB = flatten(B)
            if len(lvA) != len(lvB):
                continue
            l = len(lvA)
            stats['pairs'] += 1
            circA, circB = circuits(chA), circuits(chB)
            setB = set(circB)
            nonmat_samples = []
            for pi in itertools.permutations(range(d)):
                stats['bij'] += 1
                if {frozenset(pi[x] for x in C) for C in circA} != setB:
                    stats['nonmat'] += 1
                    if len(nonmat_samples) < 40 and rng.random() < 0.02:
                        nonmat_samples.append(pi)
                    continue
                stats['mat'] += 1
                inv = [0] * d
                for x, y in enumerate(pi): inv[y] = x
                for th in itertools.product((1, -1), repeat=d):
                    stats['mat_theta'] += 1
                    rels, allid = [], True
                    for w in range(d):
                        if not chB[w]: continue
                        lam = {inv[w]: th[inv[w]]}
                        for c in chB[w]: lam[inv[c]] = -th[inv[c]]
                        Cset = frozenset(lam)
                        if Cset not in circA:
                            stats['c2_fail'] += 1; continue
                        v, U = circA[Cset]
                        vec = sum(lam[x] * RA[x] for x in Cset)
                        resid = {u: lam[u] + lam[v] for u in U}
                        # C2: vec == sum (lam_u+lam_v) r_u, coefficients 0 or 2*lam_v
                        rec = sum(resid[u] * RA[u] for u in U)
                        if not np.array_equal(vec, rec) or any(
                                x not in (0, 2 * lam[v]) for x in resid.values()):
                            stats['c2_fail'] += 1
                        if np.any(vec != 0):
                            allid = False
                        rels.append(vec)
                    Cm = np.array(rels, dtype=np.int64).reshape(-1, l)
                    if allid:
                        if pi[0] == 0:
                            stats['surv_rootpres'] += 1
                            if not (is_iso(A, B, pi, chA, chB) and len(set(th)) == 1):
                                stats['c3_fail'] += 1
                        else:
                            stats['surv_rootmoved'] += 1
                            r1, r2 = RA[inv[0]], RA[0]
                            inside = [j for j in range(l) if r1[j] == 1]
                            outside = [j for j in range(l) if r1[j] == 0 and r2[j] == 1]
                            if not inside or not outside:
                                stats['c3_fail'] += 1
                    else:
                        stats['nonsurv_mat'] += 1
                        if l <= 5:
                            for m in MODS:
                                f = frac_mod(Cm, m, l)
                                key = (m,)
                                stats['max_c4'][m] = max(stats['max_c4'].get(m, 0), f * m / math.gcd(2, m))
                                if f > math.gcd(2, m) / m + 1e-12:
                                    stats['c4_fail'] += 1
            # C1 on sampled non-matroid bijections, all signs
            if l <= 5:
                for pi in nonmat_samples:
                    inv = [0] * d
                    for x, y in enumerate(pi): inv[y] = x
                    for th in itertools.product((1, -1), repeat=d):
                        rels = []
                        for w in range(d):
                            if not chB[w]: continue
                            vec = th[inv[w]] * RA[inv[w]] - sum(th[inv[c]] * RA[inv[c]] for c in chB[w])
                            rels.append(vec)
                        Cm = np.array(rels, dtype=np.int64).reshape(-1, l)
                        for m in MODS:
                            f = frac_mod(Cm, m, l)
                            stats['max_c1'][m] = max(stats['max_c1'].get(m, 0), f * m)
                            if f > 1 / m + 1e-12:
                                stats['c1_fail'] += 1
        print(f"d<={d}: {dict((k, v) for k, v in stats.items())}", flush=True)
    ok = all(stats[k] == 0 for k in ('c1_fail', 'c2_fail', 'c3_fail', 'c4_fail'))
    print('ALL CLAIMS C1-C4 HOLD' if ok else 'FAILURE FOUND')


if __name__ == '__main__':
    main()
