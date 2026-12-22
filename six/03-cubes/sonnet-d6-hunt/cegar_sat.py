#!/usr/bin/env python3
"""Incremental-SAT CEGAR for Meng d=6:  is there B subset Z_m, 0 in B, |B| <= K = ceil(m/6)-1, hitting every 6-cube?

Clauses (all necessary for a counterexample):
  * D(x) = {x,..,5x} rows   (L1, valid because |B| < m/6)
  * subgroup cuts |B ∩ H| >= ceil(h/6) for decided divisors h  (L2)
  * cube rows found by the exact C oracle (+ all unit images)
  * cardinality sum b_x <= K  (totalizer)
UNSAT  => no counterexample at m (rigorous).   SAT + oracle finds no cube => counterexample B.
usage: cegar_sat.py m [proven_file] [timelimit_s] [--seed2] [--solver cadical]
"""
import sys, time, math, random, os
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType, ITotalizer
from common import find_cubes, units, mask_bits, divisors, K_of
from diag_screen import diag_rows

def orbit_sets(S, m, U):
    """distinct unit images of the set S (tuple of ints)."""
    seen = set()
    for u in U:
        seen.add(tuple(sorted((u * x) % m for x in S)))
    return seen

def run(m, proven=(), tl=1800, d=6, solver='cadical153', seed2=False, maxout=48, verbose=True, orbit_cap=None,
        extra_clauses=(), forced_B=(), forbidden_B=(), log=print):
    t0 = time.time()
    K = K_of(m, d)
    U = units(m)
    if orbit_cap and len(U) > orbit_cap:
        U = [1] + random.Random(1).sample(U, orbit_cap - 1)
    S = Solver(name=solver)
    var = lambda x: x + 1           # b_x -> var x+1
    top = m
    S.add_clause([var(0)])
    for x in forced_B: S.add_clause([var(x)])
    for x in forbidden_B: S.add_clause([-var(x)])
    nclauses = 0
    seen_rows = set()
    def add_row(Sset):
        nonlocal nclauses
        key = Sset
        if key in seen_rows: return
        seen_rows.add(key)
        S.add_clause([var(x) for x in Sset]); nclauses += 1
    for r in diag_rows(m, d): add_row(r)
    # cardinality
    t = ITotalizer(lits=[var(x) for x in range(m)], ubound=K, top_id=top)
    top = t.top_id
    for cl in t.cnf.clauses: S.add_clause(cl)
    S.add_clause([-t.rhs[K]])
    # L2 cuts
    for h in divisors(m):
        if 1 < h < m and h in proven:
            need = -(-h // d)
            lits = [var(x) for x in range(0, m, m // h)]
            enc = CardEnc.atleast(lits=lits, bound=need, top_id=top, encoding=EncType.seqcounter)
            top = max(top, enc.nv)
            for cl in enc.clauses: S.add_clause(cl)
    if seed2:
        cnt = 0
        for x in range(1, m):
            for y in range(x, m):
                for a in range(1, d):
                    b = d - a
                    mm = set(); zero = False
                    for i in range(a + 1):
                        for j in range(b + 1):
                            if i == 0 and j == 0: continue
                            tt = (i * x + j * y) % m
                            if tt == 0: zero = True; break
                            mm.add(tt)
                        if zero: break
                    if not zero:
                        add_row(tuple(sorted(mm))); cnt += 1
        if verbose: log(f"  seed2 rows: {len(seen_rows)}")
    for cl in extra_clauses: S.add_clause(cl)
    it = 0; seed = 1; tsat = 0.0; torc = 0.0
    while True:
        it += 1
        if time.time() - t0 > tl:
            return ('TIMEOUT', None, it)
        ts = time.time()
        ok = S.solve()
        tsat += time.time() - ts
        if not ok:
            if verbose: log(f"m={m}: UNSAT (no hitting set |B|<={K}) after {it} iters, rows={len(seen_rows)}, {time.time()-t0:.1f}s (sat {tsat:.1f}s oracle {torc:.1f}s)")
            return ('NONE', None, it)
        model = S.get_model()
        B = [x for x in range(m) if model[x] > 0]
        to = time.time()
        cubes, st = find_cubes(m, d, B, maxout=maxout, seed=seed); seed += 1
        torc += time.time() - to
        if not cubes:
            if verbose: log(f"m={m}: COUNTEREXAMPLE |B|={len(B)} K={K} B={B}")
            return ('COUNTEREXAMPLE', B, it)
        new = 0
        for v in cubes:
            bits = tuple(mask_bits(v))
            for img in orbit_sets(bits, m, U):
                if img not in seen_rows: add_row(img); new += 1
        if verbose and (it % 20 == 1):
            log(f"  it={it} |B|={len(B)} rows={len(seen_rows)} (+{new}) t={time.time()-t0:.1f}s (sat {tsat:.1f}s oracle {torc:.1f}s)")

if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    m = int(args[0])
    pf = args[1] if len(args) > 1 else None
    tl = float(args[2]) if len(args) > 2 else 1800
    proven = set(int(l.split()[0]) for l in open(pf) if l.strip() and not l.startswith('#')) if pf and pf != '-' else set()
    solver = 'cadical153'
    for a in sys.argv:
        if a.startswith('--solver='): solver = a.split('=')[1]
    r = run(m, proven, tl, seed2='--seed2' in sys.argv, solver=solver)
    print(m, r[0], r[2], r[1] if r[0] == 'COUNTEREXAMPLE' else '')
