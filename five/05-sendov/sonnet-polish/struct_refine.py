#!/usr/bin/env python3
"""
High-precision (mpmath) refinement of optima whose critical points form a multiple cluster.
Why: when p' has an m-fold zero c0, double-precision np.roots(p') (and any coefficient-rounded polynomial)
splits the cluster by ~eps^(1/m), so |c-a| is only reproducible to ~1e-3 in doubles. We instead PARAMETRISE p by
its critical structure   p'(z) = 9 (z-c0)^m prod_i (z-c_i)  (exact multiplicity),  p(z) = int_a^z p'(w) dw,
and solve the square system  |root_j| = 1  for the (8-m+1) complex critical parameters (no symmetry imposed),
with the number of circle roots read off the SLSQP optimum.  d = |c0-a| exactly.

   python3 struct_refine.py --results results_main.json
"""
import os, sys, json, argparse, time
import numpy as np
import mpmath as mp

mp.mp.dps = 40


def p_coeffs(a, cs, ms):
    q = [mp.mpc(9)]
    for c, m in zip(cs, ms):
        for _ in range(m):
            new = q + [mp.mpc(0)]
            for i in range(len(q)):
                new[i + 1] -= c * q[i]
            q = new
    deg = len(q) - 1
    P = [q[i] / (deg + 1 - i) for i in range(len(q))] + [mp.mpc(0)]
    P[-1] -= mp.polyval(P, a)
    return P


def other_roots(a, P):
    rt = mp.polyroots(P, maxsteps=800, extraprec=300)
    k = min(range(len(rt)), key=lambda i: abs(rt[i] - a))
    return [r for i, r in enumerate(rt) if i != k], rt[k]


def cluster_crit(cr, tol=0.08):
    cr = list(cr)
    best = None
    for c in cr:
        grp = [x for x in cr if abs(x - c) < tol]
        if best is None or len(grp) > len(best):
            best = grp
    m = len(best)
    c0 = sum(best) / m
    singles = [x for x in cr if min(abs(x - y) for y in best) > 1e-30 and all(x is not y for y in best)]
    return m, c0, singles


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--results', default='results_main.json')
    ap.add_argument('--amin', type=float, default=0.30)
    ap.add_argument('--amax', type=float, default=0.90)
    args = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    R = json.load(open(os.path.join(here, args.results)))
    out = {}
    lines = []

    def P(s):
        print(s, flush=True)
        lines.append(s)

    P('# structured refinement (mp dps=40). cols: a | m(cluster) | nCircle(SLSQP) | status | d=|c0-a| | c0 | other crit | |z| of 8 roots | d for double-rounded roots')
    for key in sorted(R['best']):
        a = float(key)
        if not (args.amin - 1e-9 <= a <= args.amax + 1e-9):
            continue
        it = R['best'][key][0]
        z = np.array(it['z_re']) + 1j * np.array(it['z_im'])
        amp = mp.mpf(a)
        roots = [mp.mpc(float(x.real), float(x.imag)) for x in z]
        co = [mp.mpc(1)]
        for rt in [amp] + roots:
            new = co + [mp.mpc(0)]
            for i in range(len(co)):
                new[i + 1] -= rt * co[i]
            co = new
        dco = [co[i] * (9 - i) for i in range(9)]
        cr = mp.polyroots(dco, maxsteps=2000, extraprec=500)
        m, c0, singles = cluster_crit(cr)
        nC = int(np.sum(np.abs(z) > 1 - 1e-4))
        nunk = 2 * (1 + len(singles))
        if m < 2:
            P(f'{a:.2f} | m=1 | nC={nC} | distinct critical points: use polish_verify (KKT)')
            continue
        if nunk != nC:
            P(f'{a:.2f} | m={m} | nC={nC} | unknowns {nunk} != circle roots {nC}: skipped (not a square vertex)  c0={mp.nstr(c0, 8)}')
            continue
        K = nC

        def f(*x):
            cs = [mp.mpc(x[0], x[1])] + [mp.mpc(x[2 + 2 * k], x[3 + 2 * k]) for k in range(len(singles))]
            ms = [m] + [1] * len(singles)
            Pc = p_coeffs(amp, cs, ms)
            rts, _ = other_roots(amp, Pc)
            mods = sorted((abs(r) for r in rts), reverse=True)
            return [mods[i] - 1 for i in range(K)]

        x0 = [c0.real, c0.imag]
        for s in singles:
            x0 += [s.real, s.imag]
        t = time.time()
        try:
            sol = mp.findroot(f, x0, solver='mdnewton', tol=1e-30, maxsteps=40, verify=False)
        except Exception as e:
            P(f'{a:.2f} | m={m} | Newton failed: {e}')
            continue
        x = [sol[i] for i in range(len(x0))]
        res = max(abs(v) for v in f(*x))
        cs = [mp.mpc(x[0], x[1])] + [mp.mpc(x[2 + 2 * k], x[3 + 2 * k]) for k in range(len(singles))]
        ms = [m] + [1] * len(singles)
        Pc = p_coeffs(amp, cs, ms)
        rts, _ = other_roots(amp, Pc)
        rts = sorted(rts, key=lambda r: -abs(r))
        d = abs(cs[0] - amp)
        # sensitivity: round the 8 roots to doubles and re-evaluate d exactly in mp
        rr = [mp.mpc(float(r.real), float(r.imag)) for r in rts]
        co = [mp.mpc(1)]
        for rt in [mp.mpf(float(a))] + rr:
            new = co + [mp.mpc(0)]
            for i in range(len(co)):
                new[i + 1] -= rt * co[i]
            co = new
        dco = [co[i] * (9 - i) for i in range(9)]
        cr2 = mp.polyroots(dco, maxsteps=2000, extraprec=500)
        d_round = min(abs(c - mp.mpf(float(a))) for c in cr2)
        P(f'{a:.2f} | m={m} | nC={nC} | newton res={mp.nstr(res, 2)} ({time.time() - t:.1f}s) | d={mp.nstr(d, 25)} | c0={mp.nstr(cs[0], 12)} | '
          f'singles={[mp.nstr(c, 10) for c in cs[1:]]} | |z|={[mp.nstr(abs(r), 8) for r in rts]} | d_roundedroots={mp.nstr(d_round, 8)}')
        out[key] = dict(a=a, m=m, d=mp.nstr(d, 35), c0=[mp.nstr(cs[0].real, 35), mp.nstr(cs[0].imag, 35)],
                        singles=[[mp.nstr(c.real, 35), mp.nstr(c.imag, 35)] for c in cs[1:]],
                        roots=[[mp.nstr(r.real, 35), mp.nstr(r.imag, 35)] for r in rts],
                        moduli=[mp.nstr(abs(r), 20) for r in rts], newton_res=mp.nstr(res, 3),
                        d_from_double_rounded_roots=mp.nstr(d_round, 12), slsqp_d=it['d'])
    json.dump(out, open(os.path.join(here, 'struct_witnesses.json'), 'w'), indent=1)
    open(os.path.join(here, 'report_struct.txt'), 'w').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
