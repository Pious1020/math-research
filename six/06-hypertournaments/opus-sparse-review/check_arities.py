#!/usr/bin/env python3
"""Adversarial sanity test of the section-2 method on (n+1)-constrained classes,
where Konecny's Theorem 6.3 gives the truth, plus n=3,t=5 single constraints.
A family F of (n+1)-types is 'certified' if some non-PC member supplies tag-0
and tag-1 templates (possibly different members, same size), the sides omit
every member of F, and a,b are distinguished.  A certified class with AP would
refute the method."""
import itertools as it, sys, time
from indep import Space, all_sides, distinguishes, _cache


def dtype(sp, code):
    n = sp.n
    s = [sp.omega(code, [x for x in range(n + 1) if x != i]) for i in range(n + 1)]
    tt = [(s[i] + i) % 2 for i in range(n + 1)]
    return min(tt.count(0), tt.count(1))


def certify_family(sp, fam, pc):
    temps = {}
    for f in fam:
        if f in pc:
            continue
        for cc, p in sp.templates(sp.reps[f]):
            temps.setdefault(cc, set()).add(p)
    for g, a, b in it.product((0, 1), repeat=3):
        for P0 in sorted(temps.get(0, ())):
            for P1 in sorted(temps.get(1, ())):
                if distinguishes(a, b, P0, P1) and not (all_sides(sp, g, a, b, P0, P1) & fam):
                    return (g, a, b, P0, P1)
    return None


def run_constrained(n):
    _cache.clear()
    sp = Space(n, n + 1).build()
    q = (n + 1) // 2
    d = {i: dtype(sp, c) for i, c in enumerate(sp.reps)}
    pc = {i for i, c in enumerate(sp.reps) if sp.pair_cancelling(c)}
    assert pc == {i for i in d if d[i] <= q - 2}, (pc, d)   # Lemma 3.2
    print(f'n={n}: {len(sp.reps)} classes, d-values {d}, PC {sorted(pc)}')
    ids = sorted(d)
    bad = 0
    for k in range(1, len(ids) + 1):
        for fam in it.combinations(ids, k):
            fam = set(fam)
            S = {d[i] for i in ids if i not in fam}       # allowed d-values
            if q not in S:
                continue                                  # bounded class
            ap = (q - 1) in S or (n % 2 == 1 and S == {x for x in range(q + 1) if x % 2 == q % 2})
            w = certify_family(sp, fam, pc)
            tag = 'CERTIFIED-FAIL' if w else 'no certificate'
            flag = '  <-- CONTRADICTION' if (w and ap) else ''
            bad += bool(w and ap)
            print(f'   forbid d={sorted(d[i] for i in fam)}  allowed {sorted(S)}  AP(Thm6.3)={ap}  {tag}{flag}')
    return bad


if __name__ == '__main__':
    t0 = time.time()
    bad = 0
    for n in (3, 4, 5, 6):
        bad += run_constrained(n)
    print('contradictions with Theorem 6.3:', bad)
    # n=3, single non-PC five-vertex constraints
    _cache.clear()
    sp = Space(3, 5).build()
    pc = {i for i, c in enumerate(sp.reps) if sp.pair_cancelling(c)}
    cert = [t for t in range(len(sp.reps)) if t not in pc and certify_family(sp, {t}, pc)]
    print(f'n=3,t=5: {len(sp.reps)} classes, {len(pc)} PC; single non-PC types certified: {len(cert)} of {len(sp.reps)-len(pc)}: {cert}')
    print('time %.1fs' % (time.time() - t0))
