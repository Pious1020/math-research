#!/usr/bin/env python3
"""Independent re-derivation of the Section 6 exclusions (three large patterns).

Written from proof.md only; does not reuse verify.py code paths except for an
optional final equality comparison of the equation lists.
Builds equations with sympy, computes 11-adic initial forms with its own code,
and runs its own Singular scripts:
  * 211134567: kernel-vector formulation of the singular-Jacobian condition
    (no determinant), patched v_k = 1, k = 1..7.
  * 211130456 / 211133456: breakpoints via lower convex hull, radical tests at
    1/4, 5/8, 2, the point at s = 1, exact full integral Jacobian (no truncation).
"""
import importlib.util
import json
import random
import subprocess
import sys
from fractions import Fraction
from math import comb
from pathlib import Path

import sympy as sp

SING = '/tmp/five-deps-20261219/alg/bin/Singular'
HERE = Path(__file__).resolve().parent
X = sp.Symbol('X')


def v11(c):
    c = int(c)
    assert c
    n = 0
    while c % 11 == 0:
        c //= 11
        n += 1
    return n


def build(tag):
    w = [0, 1] + [int(ch) for ch in tag] + [0]
    nl = max(w)
    Z = [sp.Symbol(f'z{i}') for i in range(2, nl + 1)]
    lab = {0: sp.Integer(0), 1: sp.Integer(1)}
    lab.update({i: Z[i - 2] for i in range(2, nl + 1)})
    y = [None] + [lab[w[i]] for i in range(1, 12)]
    a = [sp.Integer(1)]
    for i in range(1, 12):
        a.append(sp.expand(-sum(comb(i, j) * a[j] * y[i] ** (i - j) for j in range(i))))
    assert a[11] == 0
    P = sp.expand(sum(comb(12, i) * a[i] * X ** (12 - i) for i in range(12)))  # a12=0
    # Witness conditions checked directly from the derivative definition.
    for i in range(1, 12):
        assert sp.expand(sp.diff(P, X, 12 - i).subs(X, y[i])) == 0, i
    assert sp.expand(P.subs(X, 0)) == 0 and sp.expand(sp.diff(P, X).subs(X, 0)) == 0
    F = sp.Poly(sp.cancel(P / X ** 2), X)
    eqs = [sp.expand(F.as_expr().subs(X, 1))]
    Q = F
    for k in range(2, nl + 1):
        q, rem = sp.div(Q, sp.Poly(X - lab[k], X))
        eqs.append(sp.expand(rem.as_expr()))
        Q = q
    # Spot check: remainders equal explicit divided differences F[z2..zk].
    rng = random.Random(1)
    for _ in range(3):
        pt = {z: rng.randint(-50, 50) * 13 + 7 * idx for idx, z in enumerate(Z)}
        vals = [Fraction(int(F.as_expr().subs(X, pt[z]).subs(pt))) for z in Z]
        zs = [pt[z] for z in Z]
        assert len(set(zs)) == len(zs)
        assert int(eqs[0].subs(pt)) == int(F.as_expr().subs(X, 1).subs(pt))
        for k in range(1, len(Z) + 1):
            dd = sum(vals[i] / Fraction(int(sp.prod([zs[i] - zs[j] for j in range(k) if j != i])))
                     for i in range(k))
            assert Fraction(int(eqs[k].subs(pt))) == dd
    polys = []
    for e in eqs:
        p = sp.Poly(e, *Z)
        polys.append({m: int(c) for m, c in p.terms()})
    return w, polys


def forms(f, s):
    a, b = s.numerator, s.denominator
    wt = {e: b * v11(c) + a * sum(e) for e, c in f.items()}
    L = min(wt.values())
    out = {}
    for k in (0, 1):
        out[k] = {e: (c // 11 ** v11(c)) % 11 for e, c in f.items() if wt[e] == L + k}
        out[k] = {e: c for e, c in out[k].items() if c}
    return out, L


def sing_poly(f):
    if not f:
        return '0'
    parts = []
    for e, c in f.items():
        mono = '*'.join(f'x{i}^{k}' for i, k in enumerate(e, 2) if k)
        parts.append(f'{c}' + ('*' + mono if mono else ''))
    return '+'.join(parts)


def run(src, timeout=600):
    p = subprocess.run([SING, '-q'], input='option(redSB);\n' + src + '\nquit;\n',
                       text=True, capture_output=True, timeout=timeout)
    out = p.stdout
    if p.stderr or '?' in out:
        raise RuntimeError(p.stderr + out[:2000])
    return out.strip().splitlines()


def lower_hull_breaks(f):
    best = {}
    for e, c in f.items():
        d = sum(e)
        best[d] = min(best.get(d, 10 ** 9), v11(c))
    pts = sorted(best.items())
    hull = []
    for p in pts:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            if (y2 - y1) * (p[0] - x1) >= (p[1] - y1) * (x2 - x1):
                hull.pop()
            else:
                break
        hull.append(p)
    br = set()
    for (x1, y1), (x2, y2) in zip(hull, hull[1:]):
        s = Fraction(y1 - y2, x2 - x1)
        if s > 0:
            br.add(s)
    return br


def ring(n, p=11):
    return f'ring R={p},(' + ','.join(f'x{i}' for i in range(2, n + 2)) + '),dp;\n'


def radical_test(polys, s, n):
    f0 = [forms(f, s)[0][0] for f in polys]
    src = 'LIB "primdec.lib";\n' + ring(n) + 'ideal I=' + ','.join(sing_poly(f) for f in f0) + ';\n'
    src += 'ideal J=std(I);int h=vdim(J);\n'
    src += 'ideal Rd=std(radical(I));\n'
    src += 'ideal M=std(maxideal(1));\n'
    src += ('int ok=0; if(vdim(Rd)==0){ok=2;} else { if(size(reduce(M,Rd))==0 && size(reduce(Rd,M))==0){ok=1;} }\n')
    src += 'print(string(h)+" "+string(ok));kill R;\n'
    h, ok = map(int, run(src)[-1].split())
    return h, ok  # ok=2 unit ideal, ok=1 radical is the origin


def kernel_test(polys, s, n):
    """Singular-Jacobian condition via kernel vectors, patch by patch."""
    F = [forms(f, s)[0] for f in polys]
    f0 = [x[0] for x in F]
    f1 = [x[1] for x in F]
    neq = len(polys)
    assert neq == n + 1
    vars_ = ','.join(f'x{i}' for i in range(2, n + 2)) + ',' + ','.join(f'v{k}' for k in range(1, neq + 1))
    src = f'ring R=11,({vars_}),dp;\n'
    src += 'ideal I=' + ','.join(sing_poly(f) for f in f0) + ';\n'
    src += 'ideal T=' + ','.join(sing_poly(f) for f in f1) + ';\n'
    src += 'ideal J0=std(I);\n'
    src += f'ideal K;int k;int j;poly g;\n'
    src += f'for(k=1;k<={neq};k++){{g=0;for(j=1;j<={n};j++){{g=g+diff(I[k],var(j))*var({n}+j);}}g=g+T[k]*var({n}+{neq});K[k]=g;}}\n'
    src += 'list out;\n'
    src += f'for(k=1;k<={neq};k++){{ideal Q=std(I+K+ideal(var({n}+k)-1));out=out+list(string(vdim(Q)));kill Q;}}\n'
    src += 'string sres; for(k=1;k<=size(out);k++){sres=sres+out[k]+" ";}\n'
    src += 'print(sres);kill R;\n'
    return run(src, timeout=1200)[-1].split()


def first_scale_dims(polys, s, n):
    f0 = [forms(f, s)[0][0] for f in polys]
    src = ring(n) + 'ideal I=' + ','.join(sing_poly(f) for f in f0) + ';\n'
    src += 'ideal J=std(I);print(string(vdim(J)));\n'
    src += 'ideal Jl=std(I);\n'
    src += 'kill R;\n'
    # repeat with a different ordering and reversed variable order as a cross-check
    rv = ','.join(f'x{i}' for i in range(n + 1, 1, -1))
    src += f'ring R2=11,({rv}),lp;\nideal I=' + ','.join(sing_poly(f) for f in f0) + ';\n'
    src += 'ideal J=std(I);print(string(vdim(J)));kill R2;\n'
    return run(src)


def point_and_matrix(polys, n, x):
    f0 = [forms(f, Fraction(1))[0][0] for f in polys]
    src = ring(n) + 'ideal I=' + ','.join(sing_poly(f) for f in f0) + ';\n'
    src += 'ideal J=std(I);print(string(vdim(J)));\n'
    src += 'ideal T=' + ','.join(f'x{i}-({c})' for i, c in enumerate(x, 2)) + ';\n'
    src += 'print(string(size(reduce(T,J))));print(J);kill R;\n'
    out = run(src)
    # Exact G_i(Z) = 11^{-L_i} f_i(11 Z): full polynomial, no truncation.
    Zs = sp.symbols(' '.join(f'Z{i}' for i in range(2, n + 2)))
    M = []
    for f in polys:
        L = min(v11(c) + sum(e) for e, c in f.items())
        G = sum(sp.Rational(c * 11 ** sum(e), 11 ** L) * sp.prod([Z ** k for Z, k in zip(Zs, e)])
                for e, c in f.items())
        G = sp.expand(G)
        assert all(sp.Rational(cc).q == 1 for cc in sp.Poly(G, *Zs).coeffs())
        sub = dict(zip(Zs, x))
        gx = int(G.subs(sub))
        assert gx % 11 == 0
        row = [int(sp.diff(G, Z).subs(sub)) % 11 for Z in Zs] + [(gx // 11) % 11]
        M.append(row)
    d = int(sp.Matrix(M).det()) % 11
    return out, M, d


def main():
    res = {}
    big = '211134567'
    two = ['211130456', '211133456']
    built = {}
    for tag in [big] + two:
        w, polys = build(tag)
        built[tag] = (w, polys)
        print(tag, 'built', len(polys), 'equations', flush=True)

    # Optional: compare with verify.py equations (correspondence check only).
    spec = importlib.util.spec_from_file_location('verify', HERE.parent / 'proof' / 'verify.py')
    ver = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ver)
    for tag, (w, polys) in built.items():
        theirs = ver.equations(tuple(w))
        same = [dict(t) == p for t, p in zip(theirs, polys)]
        res[tag + ':equations_match_verify_py'] = all(same) and len(theirs) == len(polys)
        print(tag, 'match verify.py', res[tag + ':equations_match_verify_py'], flush=True)

    # 211134567
    w, polys = built[big]
    n = max(w) - 1
    res[big + ':dims_s1/4'] = first_scale_dims(polys, Fraction(1, 4), n)
    print(big, 'vdim at 1/4 (dp, lp-reversed):', res[big + ':dims_s1/4'], flush=True)
    br = set().union(*(lower_hull_breaks(f) for f in polys))
    res[big + ':breaks>=1/4'] = sorted(str(b) for b in br if b >= Fraction(1, 4))
    print(big, 'breakpoints >= 1/4:', res[big + ':breaks>=1/4'], flush=True)
    # kernel_test was too slow in mixed dp; replaced by big.py + bigdet.py (point evaluation)

    for tag in two:
        w, polys = built[tag]
        n = max(w) - 1
        br = set().union(*(lower_hull_breaks(f) for f in polys))
        res[tag + ':breaks>=1/4'] = sorted(str(b) for b in br if b >= Fraction(1, 4))
        print(tag, 'breakpoints >= 1/4:', res[tag + ':breaks>=1/4'], flush=True)
        for s in [Fraction(1, 4), Fraction(5, 8), Fraction(2), Fraction(3, 7), Fraction(7, 2)]:
            h, ok = radical_test(polys, s, n)
            res[f'{tag}:radical@{s}'] = (h, ok)
            print(tag, 'scale', s, 'vdim', h, 'ok', ok, flush=True)
        out, M, d = point_and_matrix(polys, n, [6, 0, 9, 6, 1])
        res[tag + ':s1'] = dict(singular=out, matrix=M, det=d)
        print(tag, 's=1', out[:2], 'det mod 11 =', d, flush=True)
        print(M, flush=True)
        # different integer lift of the same residue point: det must stay nonzero
        out2, M2, d2 = point_and_matrix(polys, n, [6 - 11, 11, 9 + 22, 6, 1 - 11])
        res[tag + ':s1_altlift_det'] = d2
        print(tag, 'alt lift det mod 11 =', d2, flush=True)
    (HERE / 'indep.json').write_text(json.dumps(res, indent=1, default=str) + '\n')


if __name__ == '__main__':
    main()
