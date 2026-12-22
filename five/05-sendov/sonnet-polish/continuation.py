#!/usr/bin/env python3
"""
Branch-following (continuation of local optima) in a, both directions, step 0.01, from the best optima of
results_main.json at a=0.85 (descending) and a=0.60 (ascending).  At each a: re-solve the epigraph NLP from the
previous optimum, perturbed copies of it, and a few fresh asymmetric starts.  Each step's winner is re-evaluated
in mpmath (dps 30) for the polynomial with double-precision roots (so d_mp is a genuine value of d for that polynomial).
Output: curve_cont.csv  (a, branch, d_np, d_mp, nC, n_active, symdef)
"""
import os
for _k in ('OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
import json, sys, time
import numpy as np
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sendov9_epi as S
from polish_verify import mp_verify

here = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(here, 'results_main.json')))
rng = np.random.default_rng(424242)
t0 = time.time()
rows = []
sols = {}


def track(a_start, a_end, branch):
    key = f'{a_start:.2f}'
    z = np.array(R['best'][key][0]['z_re']) + 1j * np.array(R['best'][key][0]['z_im'])
    n = int(round(abs(a_end - a_start) / 0.01))
    sgn = 1 if a_end > a_start else -1
    for i in range(n + 1):
        a = round(a_start + sgn * 0.01 * i, 4)
        starts = [z] + [S.clip_disk(S.perturb(rng, z, sg)) for sg in (0.003, 0.01, 0.03, 0.1) for _ in range(3)]
        starts += [S.random_start(rng, k) for k in (1, 2, 3, 0)]
        best = None
        for z0 in starts:
            o = S.solve(a, S.clip_disk(z0))
            if o is None or np.max(np.abs(o[0])) > 1 + 1e-9:
                continue
            if best is None or o[1] > best[1]:
                best = o
        z, d, c = best[0], best[1], best[2]
        info = S.describe(a, z, d, c)
        r = np.abs(z)
        r = np.where(r > 1 - 1e-12, 1.0, r)
        dist, _, _ = mp_verify(a, r, np.angle(z), dps=30)
        rows.append((a, branch, d, float(dist[0]), info['n_circle'], info['n_active'], info['sym_defect']))
        sols[(branch, round(a, 4))] = z.copy()
        print(f'{branch} a={a:.2f} d_np={d:.12f} d_mp={mp.nstr(dist[0], 14)} nC={info["n_circle"]} nA={info["n_active"]} sd={info["sym_defect"]:.1e}  [{time.time() - t0:.0f}s]', flush=True)


track(0.85, 0.60, 'down_from_0.85')
track(0.60, 0.85, 'up_from_0.60')
with open(os.path.join(here, 'curve_cont.csv'), 'w') as f:
    f.write('a,branch,d_np,d_mp,n_circle,n_active,sym_defect\n')
    for r in rows:
        f.write(f'{r[0]:.4f},{r[1]},{r[2]:.14f},{r[3]:.14f},{r[4]},{r[5]},{r[6]:.3e}\n')
json.dump({f'{k[0]}|{k[1]}': dict(z_re=[float(x) for x in v.real], z_im=[float(x) for x in v.imag]) for k, v in sols.items()},
          open(os.path.join(here, 'cont_solutions.json'), 'w'))
print('done', time.time() - t0)
