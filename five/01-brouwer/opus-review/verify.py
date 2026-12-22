"""Independent numeric audit of the split-graph Riccati argument (Brouwer Phase 2).
Notation: B r-by-s (clique x independent), C = 1-B, a = row sums B, b = col sums C,
M_t = [[A, tC], [-tB^T, -D]], X s-by-r solves  D X + X A = t (B^T + X C X)."""
import itertools, math, sys, time
import numpy as np

def delta(d):  # claimed sharp slack
    return d - (math.sqrt(d * d + 4) + math.sqrt(d * d - 4)) / 2

def lap(B):
    r, s = B.shape; n = r + s; L = np.zeros((n, n))
    L[:r, :r] = r * np.eye(r) - np.ones((r, r)) + np.diag(B.sum(1))
    L[:r, r:] = -B; L[r:, :r] = -B.T; L[r:, r:] = np.diag(B.sum(0))
    return L

def parts(B):
    C = 1.0 - B; return C, B.sum(1), C.sum(0)

def newton_min(B, t=1.0, tol=1e-15, maxit=400):
    """Newton from X=0 (Guo-Laub monotone path to minimal nonnegative solution)."""
    r, s = B.shape; C, a, b = parts(B); X = np.zeros((s, r)); mono = True
    for _ in range(maxit):
        R = t * (B.T + X @ C @ X) - b[:, None] * X - X * a[None, :]
        P = np.diag(b) - t * X @ C; Q = np.diag(a) - t * C @ X
        K = np.kron(np.eye(r), P) + np.kron(Q.T, np.eye(s))
        try: h = np.linalg.solve(K, R.flatten(order='F'))
        except np.linalg.LinAlgError: h = np.linalg.lstsq(K, R.flatten(order='F'), rcond=None)[0]
        H = h.reshape((s, r), order='F'); mono &= bool(H.min() > -1e-10); X = X + H
        if np.abs(H).max() < tol: break
    res = np.abs(t * (B.T + X @ C @ X) - b[:, None] * X - X * a[None, :]).max()
    return X, res, mono

def fixed_point(B, t, iters):
    """Literal iteration of the proposal; returns X and whether every claimed invariant held."""
    r, s = B.shape; C, a, b = parts(B); den = a[None, :] + b[:, None]
    assert den.min() >= 1  # 0/0 never occurs
    X = np.zeros((s, r)); ok = True
    for _ in range(iters):
        Xn = t * (B.T + X @ C @ X) / den
        ok &= bool((Xn >= X - 1e-15).all())                 # increasing
        ok &= bool((Xn.sum(0) <= t + 1e-12).all())          # column sums <= t
        ok &= bool((np.abs(Xn[:, a == 0]) == 0).all())      # a_i = 0 column stays 0
        if np.abs(Xn - X).max() < 1e-16: X = Xn; break
        X = Xn
    return X, ok

def crossings(B):
    r, s = B.shape
    for i1, i2 in itertools.combinations(range(r), 2):
        for j1, j2 in itertools.permutations(range(s), 2):
            if B[i1, j1] == 0 and B[i1, j2] == 1 and B[i2, j1] == 1 and B[i2, j2] == 0:
                yield i1, i2, j1, j2

def has_P4(B):
    L = lap(B); A = (L < 0).astype(int); n = len(A)
    for q in itertools.combinations(range(n), 4):
        sub = A[np.ix_(q, q)]; deg = sorted(sub.sum(1))
        if deg == [1, 1, 2, 2] and sub.sum() == 6: return True  # P4 (3 edges, degrees 1,1,2,2)
    return False

def check(B, stats, deep=False):
    r, s = B.shape; n = r + s; C, a, b = parts(B)
    X, res, mono = newton_min(B)
    stats['maxres'] = max(stats['maxres'], res); stats['nonmono'] += (not mono)
    mu = np.linalg.eigvalsh(lap(B)); m = int(B.sum()) + r * (r - 1) // 2
    trpos = np.maximum(mu - r, 0).sum(); tcx = float(np.trace(C @ X))
    err = abs(trpos - (a.sum() - tcx)); stats['id_err'] = max(stats['id_err'], err)
    S = np.cumsum(mu[::-1]); gaps = [S[k - 1] - m - k * (k + 1) / 2 for k in range(1, n + 1)]
    for k in range(1, n + 1):  # gap_k <= -tr(CX) - (r-k)(r-k-1)/2
        stats['kbound'] = max(stats['kbound'], gaps[k - 1] + tcx + (r - k) * (r - k - 1) / 2)
    if r >= 2: stats['slack_err'] = max(stats['slack_err'], abs(max(gaps) + tcx))
    stats['colsum'] = max(stats['colsum'], X.sum(0).max() if r else 0)
    cr = list(crossings(B))
    if cr:
        stats['ncross'] += 1; slack = tcx - delta(n - 2)
        stats['lb'] = min(stats['lb'], slack); stats['eq'] += slack < 1e-9
    else:
        stats['thr_tcx'] = max(stats['thr_tcx'], abs(tcx))
    if deep:
        stats['p4mismatch'] += (bool(cr) != has_P4(B))
        for t in (0.5, 0.9, 0.99):
            Xt, ok1 = fixed_point(B, t, 20000)
            Yt, ok2 = fixed_point(np.ascontiguousarray((1.0 - B).T), t, 20000)  # swapped data
            stats['invariant_fail'] += (not ok1) + (not ok2)
            stats['compl'] = max(stats['compl'], np.abs(Yt @ Xt).sum(0).max() if r and s else 0)
            Mt = np.block([[np.diag(a), t * C], [-t * B.T, -np.diag(b)]])
            P1 = np.diag(a) - t * C @ Xt; P2 = t * Xt @ C - np.diag(b); P3 = np.diag(a) - t * Yt @ B.T
            e1, e2, e3 = (np.linalg.eigvals(P) for P in (P1, P2, P3))
            stats['re_neg'] = max(stats['re_neg'], -e3.real.min() if r else 0, e2.real.max() if s else 0)
            stats['sameS1'] = max(stats['sameS1'], np.abs(np.poly(e1) - np.poly(e3)).max())
            stats['union'] = max(stats['union'], np.abs(np.poly(np.concatenate([e1, e2])) - np.poly(np.linalg.eigvals(Mt))).max())
            for i1, i2, j1, j2 in cr:  # block >= minimal fixed point of Z = t(P + Z^2)/d
                d = n - 2; u = (d - math.sqrt(d * d - 4 * t * t)) / (2 * t); v = (d - math.sqrt(d * d + 4 * t * t)) / (2 * t)
                al, be = (u + v) / 2, (u - v) / 2
                blk = np.array([[Xt[j1, i1], Xt[j1, i2]], [Xt[j2, i1], Xt[j2, i2]]])
                stats['blockviol'] = max(stats['blockviol'], (np.array([[al, be], [be, al]]) - blk).max())

def new():
    return dict(n=0, maxres=0, nonmono=0, id_err=0, kbound=-9, slack_err=0, colsum=0, ncross=0, lb=9, eq=0,
                thr_tcx=0, p4mismatch=0, invariant_fail=0, compl=0, re_neg=0, sameS1=0, union=0, blockviol=-9)

def report(tag, st):
    print(tag, ' '.join(f'{k}={v:.3g}' if isinstance(v, float) else f'{k}={v}' for k, v in st.items()), flush=True)

if __name__ == '__main__':
    np.random.seed(20261219); t0 = time.time()
    for n in range(2, 8):  # exhaustive over all labelled r-by-s 0/1 matrices, 1 <= r,s
        st = new()
        for r in range(1, n):
            s = n - r
            for code in range(1 << (r * s)):
                B = np.array([(code >> q) & 1 for q in range(r * s)], float).reshape(r, s)
                check(B, st, deep=(n <= 6)); st['n'] += 1
        report(f'exhaustive n={n}', st)
    for n in range(8, 17):  # random, half forced to contain a crossing
        st = new()
        for it in range(250):
            r = np.random.randint(2, n - 1); s = n - r
            B = (np.random.rand(r, s) < np.random.uniform(.1, .9)).astype(float)
            if it % 2: B[:2, :2] = [[0, 1], [1, 0]]
            check(B, st, deep=(it < 40)); st['n'] += 1
        report(f'random n={n}', st)
    # Phase-1 n=11 witness (agy-split/witness_report.md) and explicit bull family
    W = np.array([[1,1,1,1,1,0],[1,1,1,1,0,1],[1,1,1,0,0,0],[1,0,0,0,0,0],[0,0,0,0,0,0]], float)
    X, res, _ = newton_min(W); print('witness n=11 tr(CX)=%.16g delta(9)=%.16g res=%.1e' % (np.trace((1-W) @ X), delta(9), res))
    for n in range(4, 41, 6):
        s = n - 2; B = np.ones((2, s)); B[0, s - 2] = 0; B[1, s - 1] = 0   # K2 + (n-4) common nbrs + 2 pendants
        X, res, _ = newton_min(B); mu = np.sort(np.linalg.eigvalsh(lap(B)))[::-1]
        print('bull n=%d tr(CX)-delta=%.2e gap2+delta=%.2e' % (n, np.trace((1-B) @ X) - delta(n-2), mu[0]+mu[1]-(2*n-5)-3+delta(n-2)))
    print('seconds %.1f' % (time.time() - t0))
