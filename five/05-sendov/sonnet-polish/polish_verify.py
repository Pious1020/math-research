#!/usr/bin/env python3
"""
Phase-1 follow-up: (1) KKT/Newton polish of each best SLSQP optimum (active-set, double precision,
FD Jacobian of the KKT residual), (2) mpmath 50-digit independent verification of d for the printed
polynomial, (3) random-perturbation local-max test, (4) fine continuation in a from the polished optimum.

   python3 polish_verify.py --results results_main.json --tag main
"""
import os
for _k in ('OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
import argparse, json, sys, time
import numpy as np
import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sendov9_epi as S

M = S.M


def fd_jac(f, u, h=1e-6):
    f0 = f(u)
    J = np.empty((len(f0), len(u)))
    for i in range(len(u)):
        e = np.zeros(len(u))
        e[i] = h
        J[:, i] = (f(u + e) - f(u - e)) / (2 * h)
    return J


def kkt_polish(a, z, iters=40, tol=1e-14):
    pr = S.get_problem(a)
    d, c = S.true_d(a, z)
    B = np.where(np.abs(z) > 1 - 1e-7)[0]
    Ai = np.where(np.abs(np.abs(c - a) - d) < 1e-6)[0]
    rows = np.concatenate((B, M + Ai))
    v0 = np.concatenate((z.real, z.imag, c.real, c.imag, [d * d]))
    Jeq = pr.jeq(v0)
    Jact = pr.jin(v0)[rows]
    # initial multipliers: least squares stationarity  g = Jeq^T mu + Jact^T lam
    Mx = np.hstack((Jeq.T, Jact.T))
    sol = np.linalg.lstsq(Mx, pr.g, rcond=None)[0]
    u = np.concatenate((v0, sol))
    ne = 2 * M

    def res(u):
        v = u[:33]
        mu = u[33:33 + ne]
        lam = u[33 + ne:]
        r1 = pr.g - pr.jeq(v).T @ mu - pr.jin(v)[rows].T @ lam
        return np.concatenate((r1, pr.ceq(v), pr.cin(v)[rows]))

    R = res(u)
    nr = np.abs(R).max()
    for it in range(iters):
        if nr < tol:
            break
        J = fd_jac(res, u)
        du = np.linalg.lstsq(J, -R, rcond=1e-13)[0]
        t = 1.0
        while t > 1e-5:
            Rn = res(u + t * du)
            if np.abs(Rn).max() < nr:
                break
            t *= 0.5
        u = u + t * du
        R = res(u)
        nr = np.abs(R).max()
    v = u[:33]
    lam = u[33 + ne:]
    zp = v[0:8] + 1j * v[8:16]
    zp = zp.copy()
    zp[B] = zp[B] / np.abs(zp[B])          # exactly on the circle
    zp = S.clip_disk(zp)
    dn, cn = S.true_d(a, zp)
    return dict(z=zp, d=dn, c=cn, kkt_res=float(nr), lam=lam, nB=len(B), nA=len(Ai),
                lam_min=float(lam.min()) if len(lam) else 0.0, s_nlp=float(np.sqrt(max(v[32], 0))))


def mp_verify(a, r, th, dps=50):
    mp.mp.dps = dps
    zs = [mp.mpf(float(rr)) * mp.expj(mp.mpf(float(tt))) for rr, tt in zip(r, th)]
    roots = [mp.mpf(float(a))] + zs
    coeffs = [mp.mpf(1)]
    for rt in roots:
        new = coeffs + [mp.mpf(0)]
        for i in range(len(coeffs)):
            new[i + 1] -= rt * coeffs[i]
        coeffs = new
    dco = [coeffs[i] * (9 - i) for i in range(9)]
    cr = mp.polyroots(dco, maxsteps=1000, extraprec=400)
    dist = sorted(abs(c - mp.mpf(float(a))) for c in cr)
    maxres = max(abs(mp.polyval(dco, c)) for c in cr)
    maxmod = max(abs(z) for z in zs)
    return dist, maxmod, maxres


def perturb_test(a, z, d0, rng, K=2400):
    worst = -1.0
    for sig in (1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 3e-2):
        for _ in range(K // 6):
            zz = S.clip_disk(z + sig * (rng.normal(size=M) + 1j * rng.normal(size=M)))
            d, _ = S.true_d(a, zz)
            worst = max(worst, d - d0)
    return worst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--results', default='results_main.json')
    ap.add_argument('--tag', default='main')
    ap.add_argument('--cont-step', type=float, default=0.01)
    ap.add_argument('--cont-from', type=float, default=0.30)
    ap.add_argument('--cont-to', type=float, default=0.60)
    args = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    t0 = time.time()
    R = json.load(open(os.path.join(here, args.results)))
    rng = np.random.default_rng(7)
    out = {}
    lines = []

    def P(s=''):
        print(s, flush=True)
        lines.append(s)

    P(f'# polish/verify of {args.results}  (mpmath dps=50, KKT Newton in double)')
    P('a      d_slsqp          d_polished          1-d      nC nA  symdef   kkt_res  lam_min   mp_d(50dig)                       pert_max(d-d0)  mp_res')
    for key in sorted(R['best']):
        a = float(key)
        it = R['best'][key][0]
        z = np.array(it['z_re']) + 1j * np.array(it['z_im'])
        pol = kkt_polish(a, z)
        zp = pol['z']
        d_pol = pol['d']
        if not (pol['kkt_res'] < 1e-9):       # KKT Newton did not converge (singular: multiple critical points): keep SLSQP point
            zp, d_pol, pol = z, it['d'], dict(pol, kkt_res=float('nan'))
        r = np.abs(zp)
        r = np.where(r > 1 - 1e-12, 1.0, r)
        th = np.angle(zp)
        dist, maxmod, maxres = mp_verify(a, r, th)
        pt = perturb_test(a, zp, d_pol, rng)
        info = S.describe(a, zp, d_pol, S.true_d(a, zp)[1])
        P(f'{a:.2f}  {it["d"]:.14f}  {d_pol:.16f}  {1 - d_pol:.6f}  {info["n_circle"]:2d} {info["n_active"]:2d}  '
          f'{info["sym_defect"]:.1e}  {pol["kkt_res"]:.1e}  {pol["lam_min"]: .2e}  {mp.nstr(dist[0], 30)}  {pt: .2e}  {mp.nstr(maxres, 3)}')
        order = np.argsort(th)
        out[key] = dict(a=a, d_double=d_pol, d_mp50=mp.nstr(dist[0], 40), d_mp_second=mp.nstr(dist[1], 20),
                        r=[float(x) for x in r[order]], theta=[float(x) for x in th[order]],
                        max_mod_minus_1=mp.nstr(maxmod - 1, 5), mp_crit_residual=mp.nstr(maxres, 5),
                        pert_max_gain=pt, kkt_res=pol['kkt_res'], lam_min=pol['lam_min'], **info,
                        crit_dist_sorted_mp=[mp.nstr(x, 25) for x in dist])
    json.dump(out, open(os.path.join(here, f'witnesses_{args.tag}.json'), 'w'), indent=1)

    # ---- false-symmetry audit from the multistart pools
    P('')
    P('# symmetry audit: best local optima per a (top distinct values); symdef = max matching |conj(z_j)-z_k|')
    for key in sorted(R['best']):
        row = [f'{it["d"]:.7f}(sd={it["sym_defect"]:.0e},nC={it["n_circle"]},nA={it["n_active"]})' for it in R['best'][key][:4]]
        st = R['stats'][key]
        P(f'a={key}: ' + '  '.join(row) + f'   | fresh runs={st.get("fresh_n")}, frac at fresh-best={st.get("fresh_frac_within_1e-7_of_fresh_best", 0):.2f}'
          f', sym_best={st["sym_best"]:.9f}, asym_best(sd>=1e-5)={st["asym_best"]:.9f}')

    # ---- fine continuation in a from polished optimum at cont-from
    P('')
    P(f'# continuation a: {args.cont_from} -> {args.cont_to} step {args.cont_step} (SLSQP re-solve + KKT polish from previous optimum)')
    key0 = f'{args.cont_from:.2f}'
    z = np.array(R['best'][key0][0]['z_re']) + 1j * np.array(R['best'][key0][0]['z_im'])
    curve = []
    a = args.cont_from
    nstep = int(round((args.cont_to - args.cont_from) / args.cont_step))
    for i in range(nstep + 1):
        a = round(args.cont_from + i * args.cont_step, 10)
        o = S.solve(a, z)
        if o is not None:
            z = o[0]
        pol = kkt_polish(a, z)
        if pol['kkt_res'] < 1e-9:
            z = pol['z']
        dd, cc = S.true_d(a, z)
        info = S.describe(a, z, dd, cc)
        curve.append((a, dd, info['n_circle'], info['n_active'], info['sym_defect'], pol['kkt_res'], pol['lam_min']))
    with open(os.path.join(here, f'curve_{args.tag}.csv'), 'w') as f:
        f.write('a,d,n_circle,n_active,sym_defect,kkt_res,lam_min\n')
        for row in curve:
            f.write(','.join(f'{x:.16g}' if isinstance(x, float) else str(x) for x in row) + '\n')
    P('a, d, nC, nA, symdef, kkt_res, lam_min   (every 5th row shown; full list in curve csv)')
    for row in curve[::5]:
        P(f'{row[0]:.3f} {row[1]:.14f} {row[2]} {row[3]} {row[4]:.1e} {row[5]:.1e} {row[6]: .2e}')
    P(f'done {time.time() - t0:.1f}s')
    open(os.path.join(here, f'report_{args.tag}.txt'), 'w').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
