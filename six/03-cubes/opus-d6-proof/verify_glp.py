"""Independent verifier for graded-LP certificates certs/glp_P.json.
Checks, in exact rational arithmetic and with brute-force subset enumeration:
  for every v in Z_P:   sum_k y_k * c_k(v) <= 1,  where c_k(v) = number of distinct pairs (v, j) in row k
  (row types: cube u -> pairs (u_I,|I|), I nonempty; diag g -> (j g, j), j=1..5; sub h -> v in hZ_P counted once)
  and sum_k y_k rhs_k >= P/6,  where rhs is 1 for cube/diag rows and (P/h)/6 for sub rows with P/h in GOOD.
Per-element (not per-class) check, so no symmetry argument is needed for validity of the dual.
Note: rows are stated for a single representative; the dual sums over the whole unit orbit uniformly:
  each row k is replaced by its average over the units lambda of Z_P (all lambda u are also valid rows)."""
import json, sys, math, itertools, glob
from fractions import Fraction
def units(P): return [l for l in range(1, P+1) if math.gcd(l, P) == 1] if P > 1 else [0]
def row_pairs(row, P):
    t, d = row['type'], row['data']
    if t == 'cube':
        S = set()
        for r in range(1, len(d)+1):
            for I in itertools.combinations(range(len(d)), r):
                S.add((sum(d[i] for i in I) % P, r))
        return S
    if t == 'diag':
        return {((j*d) % P, j) for j in range(1, 6)}
    if t == 'sub':
        return {(v, 0) for v in range(0, P, d)}   # each v once
    raise ValueError(t)
def check(fn, good):
    c = json.load(open(fn)); P = c['P']; U = units(P)
    load = [Fraction(0)] * P; total = Fraction(0)
    for row in c['rows']:
        y = Fraction(row['y']); assert y >= 0
        if row['type'] == 'sub':
            h = row['data']; assert P % h == 0 and 1 < h and (P // h) in good, ('sub row not justified', P, h)
            rhs = Fraction(P // h, 6)
        else:
            rhs = Fraction(1)
        assert Fraction(row['rhs']) == rhs or row['type'] == 'sub', (row, rhs)
        total += y * rhs
        # average over the unit orbit: each image row gets weight y/|U|
        for l in U:
            pr = row_pairs(row, P)
            cnt = {}
            for (v, j) in pr:
                lv = (l * v) % P if P > 1 else 0
                cnt[lv] = cnt.get(lv, 0) + 1
            for v, k in cnt.items(): load[v] += y * k / len(U)
    mx = max(load)
    ok = mx <= 1 and total >= Fraction(P, 6)
    return ok, P, mx, total
if __name__ == '__main__':
    files = sorted(glob.glob('certs/glp_*.json'), key=lambda f: int(f.split('_')[1].split('.')[0]))
    good = set(); allok = True
    for fn in files:
        ok, P, mx, total = check(fn, good)
        if ok: good.add(P)
        allok &= ok
        print(f'P={P} {"OK" if ok else "FAIL"} max load={mx} (<=1) bound={total} = {float(total):.5f} >= P/6={P/6:.5f}', flush=True)
    print('ALL OK' if allok else 'SOME FAILED', 'good =', sorted(good))
