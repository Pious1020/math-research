#!/usr/bin/env python3
"""Pick, for every grid a, the best mp-verified polynomial among: multistart pool (results_main.json) and
continuation branches (cont_solutions.json).  Writes witness_best.json and SUMMARY_table.md."""
import os
for _k in ('OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
import json, sys
import numpy as np
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sendov9_epi as S
from polish_verify import mp_verify

here = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(here, 'results_main.json')))
C = json.load(open(os.path.join(here, 'cont_solutions.json'))) if os.path.exists(os.path.join(here, 'cont_solutions.json')) else {}


def mpd(a, z):
    r = np.abs(z)
    r = np.where(r > 1 - 1e-12, 1.0, r)
    dist, maxmod, res = mp_verify(a, r, np.angle(z), dps=40)
    return dist[0], maxmod, res, r


out = {}
lines = ['| a | d (mp-verified, printed polynomial) | 1-d | source | roots on circle | interior roots r | sym defect | d from SLSQP/np.roots |',
         '|---|---|---|---|---|---|---|---|']
for key in sorted(R['best']):
    a = float(key)
    cands = []
    for k, it in enumerate(R['best'][key][:6]):
        cands.append((f'main#{k}:{it["src"]}', np.array(it['z_re']) + 1j * np.array(it['z_im']), it['d']))
    for ck, v in C.items():
        br, aa = ck.split('|')
        if abs(float(aa) - a) < 1e-9:
            z = np.array(v['z_re']) + 1j * np.array(v['z_im'])
            cands.append((f'cont:{br}', z, S.true_d(a, z)[0]))
    best = None
    for name, z, dnp in cands:
        d, maxmod, res, r = mpd(a, z)
        if best is None or d > best[0]:
            best = (d, name, z, dnp, maxmod, res, r)
    d, name, z, dnp, maxmod, res, r = best
    order = np.argsort(np.angle(z))
    zz = z[order]
    rr = np.where(np.abs(zz) > 1 - 1e-12, 1.0, np.abs(zz))
    th = np.angle(zz)
    info = S.describe(a, z, dnp, S.true_d(a, z)[1])
    inner = [f'{x:.4f}' for x in rr if x < 1]
    out[key] = dict(a=a, d_mp40=mp.nstr(d, 30), source=name, r=[repr(float(x)) for x in rr], theta=[repr(float(x)) for x in th],
                    max_mod_minus_1_mp=mp.nstr(maxmod - 1, 5), crit_residual_mp=mp.nstr(res, 3), **info)
    lines.append(f'| {a:.2f} | {mp.nstr(d, 15)} | {mp.nstr(1 - d, 6)} | {name} | {info["n_circle"]} | {",".join(inner) or "-"} | {info["sym_defect"]:.1e} | {dnp:.10f} |')
    print(lines[-1], flush=True)
json.dump(out, open(os.path.join(here, 'witness_best.json'), 'w'), indent=1)
open(os.path.join(here, 'SUMMARY_table.md'), 'w').write('\n'.join(lines) + '\n')
