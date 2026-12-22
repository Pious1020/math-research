#!/usr/bin/env python3
"""
Degree-9 Sendov, phase 1: epigraph (SLSQP) maximisation of the nearest-critical-point
distance from a fixed real root a, over all monic degree-9 polynomials with
  p(z) = (z-a) * prod_{j=1..8}(z-z_j),   |z_j| <= 1   (z_j complex, NO symmetry imposed).

d(p) = min_k |c_k - a|,  c_k = zeros of p'.   Sendov: d(p) <= 1.   We maximise d.

Smooth NLP (so no root-labelling problems):
  variables  v = (Re z[8], Im z[8], Re c[8], Im c[8], s)         (33 reals, s = d^2)
  max s
  s.t. coefficient identity  (9-m)*P_m(a,z) = 9*S_m(c),  m=1..8     (16 real equalities)
         <=> prod(x-c_k)*9 == p'(x)  as polynomials, so c is exactly the multiset of zeros of p'
       |z_j|^2 <= 1                                                 (8)
       |c_k-a|^2 - s >= 0                                          (8)
Because the c_k are tied to p' by a polynomial identity, the optimiser cannot "hide" a critical point.
All reported d are re-evaluated from scratch with np.roots(p') on the final roots.

Usage:  python3 sendov9_epi.py --tag run1 --tmax 420
"""
import os
for _k in ('OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
import argparse, json, time
import numpy as np
from scipy.optimize import minimize, linear_sum_assignment

N = 9
M = 8
IDX = np.arange(M)
MM = np.arange(1, M + 1)


# ----------------------------------------------------------------------------- evaluation
def true_crit(a, z):
    p = np.poly(np.concatenate(([a], z)))
    return np.roots(p[:-1] * np.arange(N, 0, -1))


def true_d(a, z):
    c = true_crit(a, z)
    return float(np.min(np.abs(c - a))), c


def clip_disk(z):
    r = np.abs(z)
    return np.where(r > 1.0, z / np.where(r > 0, r, 1.0), z)


# ----------------------------------------------------------------------------- NLP pieces
class Problem:
    def __init__(self, a):
        self.a = a
        self.g = np.zeros(33)
        self.g[32] = -1.0
        self.cons = [dict(type='eq', fun=self.ceq, jac=self.jeq),
                     dict(type='ineq', fun=self.cin, jac=self.jin)]

    @staticmethod
    def unpack(v):
        return v[0:8] + 1j * v[8:16], v[16:24] + 1j * v[24:32]

    def ceq(self, v):
        z, c = self.unpack(v)
        P = np.poly(np.concatenate(([self.a], z)))
        S = np.poly(c)
        F = (N - MM) * P[1:M + 1] - N * S[1:M + 1]
        return np.concatenate((F.real, F.imag))

    def jeq(self, v):
        z, c = self.unpack(v)
        P = np.poly(np.concatenate(([self.a], z)))
        S = np.poly(c)
        Q = np.empty((M, M), complex)
        R = np.empty((M, M), complex)
        Q[:, 0] = 1.0
        R[:, 0] = 1.0
        for k in range(1, M):
            Q[:, k] = P[k] + z * Q[:, k - 1]
            R[:, k] = S[k] + c * R[:, k - 1]
        A = -((N - MM)[:, None]) * Q.T
        B = N * R.T
        J = np.zeros((2 * M, 33))
        J[:M, 0:8] = A.real
        J[:M, 8:16] = -A.imag
        J[M:, 0:8] = A.imag
        J[M:, 8:16] = A.real
        J[:M, 16:24] = B.real
        J[:M, 24:32] = -B.imag
        J[M:, 16:24] = B.imag
        J[M:, 24:32] = B.real
        return J

    def cin(self, v):
        z, c = self.unpack(v)
        return np.concatenate((1.0 - np.abs(z) ** 2, np.abs(c - self.a) ** 2 - v[32]))

    def jin(self, v):
        J = np.zeros((2 * M, 33))
        J[IDX, IDX] = -2 * v[0:8]
        J[IDX, 8 + IDX] = -2 * v[8:16]
        J[M + IDX, 16 + IDX] = 2 * (v[16:24] - self.a)
        J[M + IDX, 24 + IDX] = 2 * v[24:32]
        J[M + IDX, 32] = -1.0
        return J


_PROBS = {}


def get_problem(a):
    if a not in _PROBS:
        _PROBS[a] = Problem(a)
    return _PROBS[a]


def start_vec(a, z):
    c = true_crit(a, z)
    d2 = float(np.min(np.abs(c - a) ** 2))
    return np.concatenate((z.real, z.imag, c.real, c.imag, [d2]))


def run_slsqp(a, z0, maxiter=300, ftol=1e-14):
    pr = get_problem(a)
    v0 = start_vec(a, z0)
    try:
        res = minimize(lambda v: -v[32], v0, jac=lambda v: pr.g, method='SLSQP',
                       constraints=pr.cons, options=dict(maxiter=maxiter, ftol=ftol))
    except Exception:
        return None, None
    x = res.x
    z = x[0:8] + 1j * x[8:16]
    if not np.all(np.isfinite(z)):
        return None, res
    return z, res


def solve(a, z0, passes=2, maxiter=300):
    """SLSQP from z0, then re-seed (c recomputed exactly from roots) up to `passes` times.
    Returns (z, d, c, nit)."""
    best = None
    z = z0
    nit = 0
    for ip in range(passes):
        zn, res = run_slsqp(a, z, maxiter=maxiter)
        if zn is None:
            break
        nit += int(res.nit) if res is not None else 0
        zn = clip_disk(zn)
        d, c = true_d(a, zn)
        if best is None or d > best[1] + 1e-13:
            improved = best is None or d > best[1] + 1e-11
            best = (zn, d, c)
            z = zn
            if not improved:
                break
        else:
            break
    if best is None:
        return None
    return best[0], best[1], best[2], nit


# ----------------------------------------------------------------------------- descriptors
def sym_defect(z):
    cost = np.abs(np.conj(z)[:, None] - z[None, :])
    r, cidx = linear_sum_assignment(cost)
    return float(cost[r, cidx].max())


def describe(a, z, d, c):
    r = np.abs(z)
    act = np.abs(np.abs(c - a) - d) < 1e-6
    dz = np.abs(z[:, None] - z[None, :]) + 10 * np.eye(M)
    return dict(n_circle=int(np.sum(r > 1 - 1e-7)),
                n_active=int(np.sum(act)),
                sym_defect=sym_defect(z),
                n_realroots=int(np.sum(np.abs(z.imag) < 1e-7)),
                min_root_sep=float(dz.min()),
                min_r=float(r.min()))


# ----------------------------------------------------------------------------- starts
def random_start(rng, kind):
    if kind == 0:      # uniform in disk
        r = np.sqrt(rng.random(M))
        th = rng.uniform(-np.pi, np.pi, M)
    elif kind == 1:    # all on circle
        r = np.ones(M)
        th = rng.uniform(-np.pi, np.pi, M)
    elif kind == 2:    # near circle
        r = 1.0 - 0.35 * rng.random(M) ** 2
        th = rng.uniform(-np.pi, np.pi, M)
    elif kind == 3:    # biased to the left half plane (critical points must avoid disk about a)
        r = 1.0 - 0.25 * rng.random(M) ** 2
        th = np.pi + rng.normal(0, 1.1, M)
    else:              # a few clustered roots + circle roots
        r = 1.0 - 0.2 * rng.random(M) ** 2
        th = rng.uniform(-np.pi, np.pi, M)
        k = rng.integers(2, 5)
        th[:k] = rng.normal(rng.uniform(-np.pi, np.pi), 0.35, k)
    return r * np.exp(1j * th)


def perturb(rng, z, sig):
    r = np.abs(z)
    th = np.angle(z)
    r2 = np.clip(r + sig * rng.normal(size=M) * (r < 1 - 1e-6) + (-np.abs(sig * rng.normal(size=M)) * (r >= 1 - 1e-6)) * 0.5, 0.0, 1.0)
    th2 = th + sig * rng.normal(size=M) * 2.0
    return r2 * np.exp(1j * th2)


# ----------------------------------------------------------------------------- pool
class Pool:
    def __init__(self, K=14):
        self.items = []
        self.K = K

    def add(self, a, z, d, c, src):
        for it in self.items:
            if abs(it['d'] - d) < 1e-8:
                return False
        self.items.append(dict(d=d, z=z.copy(), src=src))
        self.items.sort(key=lambda t: -t['d'])
        self.items = self.items[:self.K]
        return True

    def top(self, k):
        return self.items[:k]


def ser(a, it):
    z = it['z']
    d, c = true_d(a, z)
    info = describe(a, z, d, c)
    order = np.argsort(np.angle(z))
    z = z[order]
    return dict(a=a, d=d, src=it['src'],
                z_re=[float(t) for t in z.real], z_im=[float(t) for t in z.imag],
                r=[float(t) for t in np.abs(z)], theta=[float(t) for t in np.angle(z)],
                c_re=[float(t) for t in c.real], c_im=[float(t) for t in c.imag],
                dist_c=[float(t) for t in np.abs(c - a)], **info)


def hist_stats(v):
    v = dict(v)
    ds = np.array(v.pop('fresh_ds'))
    if len(ds):
        top = float(ds.max())
        v['fresh_n'] = int(len(ds))
        v['fresh_frac_within_1e-7_of_fresh_best'] = float(np.mean(ds > top - 1e-7))
        keys, cnt = np.unique(np.round(ds, 6), return_counts=True)
        o = np.argsort(-keys)[:8]
        v['fresh_top_local_values'] = [[float(keys[i]), int(cnt[i])] for i in o]
    return v


# ----------------------------------------------------------------------------- driver
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tag', default='run')
    ap.add_argument('--a', default=','.join(f'{x:.2f}' for x in np.arange(0.10, 0.9501, 0.05)))
    ap.add_argument('--nfresh', type=int, default=80, help='fresh random starts per (a, sweep)')
    ap.add_argument('--nseed', type=int, default=6, help='neighbour/own seeds per (a, sweep)')
    ap.add_argument('--sweeps', type=int, default=3)
    ap.add_argument('--seed', type=int, default=20261219)
    ap.add_argument('--tmax', type=float, default=300.0)
    ap.add_argument('--outdir', default=os.path.dirname(os.path.abspath(__file__)))
    args = ap.parse_args()

    A = [float(t) for t in args.a.split(',')]
    t0 = time.time()
    logf = open(os.path.join(args.outdir, f'scan_{args.tag}.log'), 'w')

    def log(msg):
        line = f'[{time.time() - t0:7.1f}s] {msg}'
        print(line, flush=True)
        logf.write(line + '\n')
        logf.flush()

    log(f'args {vars(args)}')
    pools = {a: Pool() for a in A}
    stats = {a: dict(runs=0, fresh_best=0.0, sym_best=0.0, asym_best=0.0, nsym=0, nasym=0, fresh_ds=[]) for a in A}
    nruns = 0
    for sweep in range(args.sweeps):
        order = list(range(len(A))) if sweep % 2 == 0 else list(range(len(A) - 1, -1, -1))
        for ia in order:
            a = A[ia]
            if time.time() - t0 > args.tmax:
                break
            rng = np.random.default_rng([args.seed, sweep, int(round(a * 1e6))])
            starts = []
            for kind_i in range(args.nfresh):
                starts.append((random_start(rng, kind_i % 5), f'fresh{kind_i % 5}'))
            # continuation seeds: neighbours then own pool (+ perturbed copies)
            for nb in (ia - 1, ia + 1):
                if 0 <= nb < len(A):
                    for it in pools[A[nb]].top(args.nseed // 2):
                        starts.append((it['z'], f'nb{A[nb]:.2f}'))
                        starts.append((perturb(rng, it['z'], 0.03), f'nb{A[nb]:.2f}p'))
            for it in pools[a].top(args.nseed):
                starts.append((perturb(rng, it['z'], 0.05), 'own_p05'))
                starts.append((perturb(rng, it['z'], 0.20), 'own_p20'))
            bestd = pools[a].items[0]['d'] if pools[a].items else 0.0
            newbest = None
            tv = time.time()
            for z0, src in starts:
                if time.time() - t0 > args.tmax:
                    break
                out = solve(a, clip_disk(z0))
                nruns += 1
                stats[a]['runs'] += 1
                if out is None:
                    continue
                z, d, c, nit = out
                if not np.isfinite(d) or np.max(np.abs(z)) > 1 + 1e-9:
                    continue
                sd = sym_defect(z)
                if sd < 1e-5:
                    stats[a]['nsym'] += 1
                    stats[a]['sym_best'] = max(stats[a]['sym_best'], d)
                else:
                    stats[a]['nasym'] += 1
                    stats[a]['asym_best'] = max(stats[a]['asym_best'], d)
                if src.startswith('fresh'):
                    stats[a]['fresh_best'] = max(stats[a]['fresh_best'], d)
                    stats[a]['fresh_ds'].append(d)
                pools[a].add(a, z, d, c, src)
                if d > bestd + 1e-9:
                    bestd = d
                    newbest = (d, src)
            log(f'sweep {sweep} a={a:.2f} starts={len(starts)} best={pools[a].items[0]["d"]:.12f} '
                f'(new:{newbest}) top3={[round(t["d"], 6) for t in pools[a].top(3)]} '
                f'fresh_best={stats[a]["fresh_best"]:.9f} sym_best={stats[a]["sym_best"]:.9f} '
                f'asym_best={stats[a]["asym_best"]:.9f} dt={time.time() - tv:.1f}s')
            with open(os.path.join(args.outdir, f'results_{args.tag}.json'), 'w') as f:
                json.dump(dict(args=vars(args), elapsed=time.time() - t0, nruns=nruns,
                               stats={f'{k:.2f}': hist_stats(v) for k, v in stats.items()},
                               best={f'{k:.2f}': [ser(k, it) for it in pools[k].top(6)] for k in A if pools[k].items}),
                          f, indent=1)
    log(f'done nruns={nruns} elapsed={time.time() - t0:.1f}s')
    for a in A:
        if pools[a].items:
            it = pools[a].items[0]
            s = ser(a, it)
            log(f'FINAL a={a:.2f} d={s["d"]:.12f} n_circle={s["n_circle"]} n_active={s["n_active"]} '
                f'sym_defect={s["sym_defect"]:.2e} src={s["src"]}')


if __name__ == '__main__':
    main()
