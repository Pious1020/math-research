"""Exhaustive over all labeled graphs on n<=7 vertices, all k=1..n-1:
 (1) projector deficit inequality  Delta_k >= sum_{i<j} c_ij^2  (P = top-k eigenprojector of L);
 (2) min Delta_k over non-threshold graphs vs delta_n = N-(sqrt(N^2+4)+sqrt(N^2-4))/2, N=n-2;
 (3) min of sum c^2 over non-threshold graphs."""
import sys
import numpy as np
from itertools import combinations

def run(n, chunk=1 << 16):
    pairs = list(combinations(range(n), 2))
    E = len(pairs)
    iu = np.array([p[0] for p in pairs]); ju = np.array([p[1] for p in pairs])
    N = n - 2
    dform = N - (np.sqrt(N * N + 4.0) + np.sqrt(N * N - 4.0)) / 2 if N >= 2 else np.nan
    stats = dict(viol_gap=0, viol_tie=0, worst_gap=np.inf, worst_tie=np.inf, tested=0, ties=0,
                 min_nt=np.inf, min_nt_arg=None, min_nt_c2=np.inf, min_nt_c2_arg=None, ratio_min=np.inf)
    for start in range(0, 1 << E, chunk):
        masks = np.arange(start, min(start + chunk, 1 << E), dtype=np.int64)
        bits = ((masks[:, None] >> np.arange(E)) & 1).astype(float)
        A = np.zeros((len(masks), n, n))
        A[:, iu, ju] = bits; A[:, ju, iu] = bits
        deg = A.sum(2); m = deg.sum(1) / 2
        L = -A.copy(); L[:, range(n), range(n)] = deg
        w, V = np.linalg.eigh(L); w = w[:, ::-1]; V = V[:, :, ::-1]
        B = 1 - A
        X = A @ B.transpose(0, 2, 1) - A
        bad = (X > 0.5) & (X.transpose(0, 2, 1) > 0.5)
        thr = ~bad.reshape(len(masks), -1).any(1)
        cs = np.cumsum(w, 1)
        for k in range(1, n):
            D = m + k * (k + 1) / 2 - cs[:, k - 1]
            gap = w[:, k - 1] - w[:, k]
            Vk = V[:, :, :k]
            P = Vk @ Vk.transpose(0, 2, 1)
            d = np.diagonal(P, axis1=1, axis2=2)
            mn = np.minimum(d[:, :, None], d[:, None, :]); mx = np.maximum(d[:, :, None], d[:, None, :])
            C = np.where(A > 0, 1 - mx + P, mn - P)
            C[:, range(n), range(n)] = 0
            s = (C ** 2).sum((1, 2)) / 2
            slack = D - s
            tie = gap < 1e-8
            stats['tested'] += len(masks); stats['ties'] += int(tie.sum())
            for flag, key in ((~tie, 'gap'), (tie, 'tie')):
                if flag.any():
                    sl = slack[flag]
                    stats['viol_' + key] += int((sl < -1e-9).sum())
                    stats['worst_' + key] = min(stats['worst_' + key], float(sl.min()))
            nt = ~thr
            if nt.any():
                j = np.flatnonzero(nt)[np.argmin(D[nt])]
                if D[j] < stats['min_nt']:
                    stats['min_nt'] = float(D[j]); stats['min_nt_arg'] = (int(masks[j]), k, float(s[j]))
                good = nt & ~tie
                if good.any():
                    j2 = np.flatnonzero(good)[np.argmin(s[good])]
                    if s[j2] < stats['min_nt_c2']:
                        stats['min_nt_c2'] = float(s[j2]); stats['min_nt_c2_arg'] = (int(masks[j2]), k, float(D[j2]))
                    rr = D[good] / np.maximum(s[good], 1e-300)
                    stats['ratio_min'] = min(stats['ratio_min'], float(rr.min()))
    stats['delta_formula'] = float(dform)
    return stats

if __name__ == '__main__':
    for n in range(4, int(sys.argv[1]) + 1 if len(sys.argv) > 1 else 8):
        st = run(n)
        print(n, {k: (round(v, 12) if isinstance(v, float) else v) for k, v in st.items()}, flush=True)
