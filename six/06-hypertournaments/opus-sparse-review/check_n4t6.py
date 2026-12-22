#!/usr/bin/env python3
"""Arity 4, six-vertex constraints: re-check every finite claim of proof.md
sections 4-5 with indep.py, then search all templates for all non-PC types."""
import itertools as it, json, sys, time
from collections import Counter
from pathlib import Path
from indep import Space, all_sides, distinguishes, side_classes

T0 = time.time()
sp = Space(4, 6).build()
print('classes', len(sp.reps), 'burnside', sp.burnside())
pc = [i for i, c in enumerate(sp.reps) if sp.pair_cancelling(c)]
print('pair-cancelling class ids', pc)

# ---- X59 -------------------------------------------------------------
c = sum(1 << sp.idx[T] for T in [(0, 1, 2, 4), (0, 1, 2, 5), (0, 2, 3, 4), (0, 2, 4, 5)])
print('X59 code', c, 'class', sp.cls(c), 'orbit', len(sp.orbit(c)))
print('link (3,5) in order 4,0,1,2 :', sp.links(c, 3, 5, (4, 0, 1, 2)))
print('link (3,5) in order 2,1,0,4 :', sp.links(c, 3, 5, (2, 1, 0, 4)))
for order in [(4, 0, 1, 2), (2, 1, 0, 4)]:
    q = sp.omega(c, order)
    A = [sp.omega(c, (3,) + J) for J in it.combinations(order, 3)]
    B = [sp.omega(c, (5,) + J) for J in it.combinations(order, 3)]
    print(' order', order, 'quartet', q, 'a(=3) list', A, 'b(=5) list', B)
# all pairs with a constant ordered link
for u, v in it.combinations(range(6), 2):
    rest = [x for x in range(6) if x not in (u, v)]
    cs = [o for o in it.permutations(rest) if len(set(sp.links(c, u, v, o))) == 1]
    if cs:
        print(' constant pair', (u, v), 'orders', cs)
orb = sp.orbit(c)
print('min #ones over orbit', min(bin(z).count('1') for z in orb))
W = Counter()
for p in it.permutations(range(6)):   # vertex p[0] first, others in order p[1:]
    if all(sp.omega(c, [p[i] for i in Q]) == 0 for Q in it.combinations(range(1, 6), 4)):
        W[sum(sp.omega(c, [p[0]] + [p[i] for i in J]) for J in it.combinations(range(1, 6), 3))] += 1
print('orders with zero base quartets: one-point weight histogram', dict(W))
# section 4 template directly (all backgrounds zero)
P0 = ((0,), (0, 1, 0, 1), (1, 0, 1, 0))
temps = sp.templates(c)
print('X59 has', len(temps), 'distinct (tag,pattern) templates')
sec4 = {}
for order, tag in [((4, 0, 1, 2), 0), ((2, 1, 0, 4), 1)]:
    base = (sp.omega(c, order),)
    A = tuple(sp.omega(c, (3,) + J) for J in it.combinations(order, 3))
    B = tuple(sp.omega(c, (5,) + J) for J in it.combinations(order, 3))
    sec4[tag] = (base, A, B)
    assert sp.cls(sp.force(tag, sec4[tag])) == 59
S = all_sides(sp, 0, 0, 0, sec4[0], sec4[1])
print('section 4 template (g=a=b=0): 59 in sides?', 59 in S, '| distinguishes', distinguishes(0, 0, sec4[0], sec4[1]))

# ---- the 12 templates of templates.json ----------------------------------
rows = json.loads((Path(__file__).resolve().parent.parent / 'obstruction' / 'templates.json').read_text())
ok = []
for t, g, a, b, u, v in rows:
    P = [((w[0],), tuple(w[1]), tuple(w[2])) for w in (u, v)]
    f0, f1 = sp.cls(sp.force(0, P[0])), sp.cls(sp.force(1, P[1]))
    S = all_sides(sp, g, a, b, P[0], P[1])
    good = f0 == f1 == t and t not in S and distinguishes(a, b, *P) and t not in pc
    ok.append(good)
    print('row', t, 'force classes', f0, f1, 'side classes', len(S), 't in sides', t in S, 'OK' if good else 'FAIL')
print('all 12 rows independently confirmed:', all(ok), 'distinct', len({r[0] for r in rows}))

# ---- exhaustive search over all templates and backgrounds -----------------
found = {}
for t, rep in enumerate(sp.reps):
    if t in pc:
        continue
    temps = sp.templates(rep)
    T0s = sorted(p for cc, p in temps if cc == 0)
    T1s = sorted(p for cc, p in temps if cc == 1)
    wit = None
    for g, a, b in it.product((0, 1), repeat=3):
        for P0 in T0s:
            for P1 in T1s:
                if not distinguishes(a, b, P0, P1):
                    continue
                if t not in all_sides(sp, g, a, b, P0, P1):
                    wit = (g, a, b, P0, P1)
                    break
            if wit: break
        if wit: break
    if wit:
        found[t] = wit
print('types certified by exhaustive template search:', sorted(found))
print('count', len(found), 'time %.1fs' % (time.time() - T0))
json.dump({str(k): v for k, v in found.items()}, open(Path(__file__).resolve().parent / 'found_n4t6.json', 'w'))
