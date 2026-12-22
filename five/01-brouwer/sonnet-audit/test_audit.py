"""Independent audit of ../search.py (read only). Single process, ~minutes.

Independent pieces (nothing below reuses search.py logic except where we CALL it under test):
  * edge order: itertools.combinations (same order certify.py assumes), own hex encode/decode
  * Laplacian: built from incidence-style per-edge sum, not np.triu/transposes
  * threshold: forbidden induced 4-vertex subgraphs (2K2, P4, C4), not iterative peeling
  * gap: scipy.linalg.eigh / mpmath (50 digits), Ky Fan top-k sum - m - k(k+1)/2
  * ground truth: exhaustive labeled enumeration n<=7 (superset of the networkx atlas, which is not installed)
"""
import sys, json, time, itertools, importlib.util
from pathlib import Path
import numpy as np
import scipy.linalg as sla
import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
spec = importlib.util.spec_from_file_location('search', ROOT / 'search.py')
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)

LOG = []
FAIL = []
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def check(cond, msg):
    if not cond:
        FAIL.append(msg); log('FAIL:', msg)
    return cond
T0 = time.time()
def el(): return f'[{time.time()-T0:6.1f}s]'

# ---------- independent primitives ----------
def edges(n): return list(itertools.combinations(range(n), 2))
def enc(n, adj):                       # own encoder from set-of-edges adjacency matrix
    return hex(sum(1 << i for i, (a, b) in enumerate(edges(n)) if adj[a][b]))
def dec(n, code):
    mask = int(code, 16)
    assert mask.bit_length() <= n * (n - 1) // 2
    A = [[0]*n for _ in range(n)]
    for i, (a, b) in enumerate(edges(n)):
        if mask >> i & 1: A[a][b] = A[b][a] = 1
    return A
def lap_np(A):
    n = len(A); L = np.zeros((n, n))
    for a, b in itertools.combinations(range(n), 2):
        if A[a][b]:
            L[a, a] += 1; L[b, b] += 1; L[a, b] -= 1; L[b, a] -= 1
    return L
def is_threshold_ind(A):               # no induced 2K2 / P4 / C4
    n = len(A)
    for q in itertools.combinations(range(n), 4):
        sub = [[A[a][b] for b in q] for a in q]
        deg = sorted(sum(r) for r in sub); e = sum(deg) // 2
        if (e == 2 and deg == [1,1,1,1]) or (e == 3 and deg == [1,1,2,2]) or (e == 4 and deg == [2,2,2,2]):
            return False
    return True
def gap_scipy(A, k):
    L = lap_np(A); w = sla.eigh(L, eigvals_only=True)[::-1]
    m = sum(map(sum, A)) // 2
    return float(w[:k].sum()) - m - k*(k+1)//2
mp.mp.dps = 50
def gap_mp(A, k):
    n = len(A); L = mp.zeros(n)
    for a, b in itertools.combinations(range(n), 2):
        if A[a][b]:
            L[a,a] += 1; L[b,b] += 1; L[a,b] -= 1; L[b,a] -= 1
    w = sorted(mp.eigsy(L, eigvals_only=True), reverse=True)
    m = sum(map(sum, A)) // 2
    return sum(w[:k]) - m - k*(k+1)//2

rng = np.random.default_rng(20261219)
def rand_adj(n, p):
    A = [[0]*n for _ in range(n)]
    for a, b in itertools.combinations(range(n), 2):
        if rng.random() < p: A[a][b] = A[b][a] = 1
    return A
def rand_threshold(n):                 # build by isolated/dominating additions
    A = [[0]*n for _ in range(n)]
    for v in range(1, n):
        if rng.random() < .5:
            for u in range(v): A[u][v] = A[v][u] = 1
    return A

# ---------- T1: encoding ----------
def t1():
    log(el(), 'T1 encoding: search.bits vs independent encode/decode')
    cnt = 0
    for n in range(1, 17):
        cases = [[[0]*n for _ in range(n)], [[int(i != j) for j in range(n)] for i in range(n)]]
        cases += [rand_adj(n, p) for p in (.1, .3, .5, .7, .9) for _ in range(6)]
        for A in cases:
            a = np.array(A, dtype=np.int8)
            h = S.bits(a)
            check(h == enc(n, A), f'bits mismatch n={n} {h} vs {enc(n, A)}')
            check(dec(n, h) == A, f'roundtrip n={n}')
            cnt += 1
    log('  graphs checked', cnt)

# ---------- T2: threshold ----------
def t2():
    log(el(), 'T2 threshold: peeling vs forbidden-induced-subgraph')
    bad = 0; cnt = 0; nt = 0
    for n in range(1, 8):               # exhaustive labeled n<=6, sample n=7..16
        if n <= 6:
            gs = []
            E = edges(n)
            for mask in range(1 << len(E)):
                A = [[0]*n for _ in range(n)]
                for i, (a, b) in enumerate(E):
                    if mask >> i & 1: A[a][b] = A[b][a] = 1
                gs.append(A)
        else:
            gs = [rand_adj(n, p) for p in (.2,.5,.8) for _ in range(200)] + [rand_threshold(n) for _ in range(100)]
        for A in gs:
            a = np.array(A, dtype=np.int8)
            r = S.threshold(a.copy()); e = is_threshold_ind(A)
            cnt += 1; nt += e
            if r != e: bad += 1
    for n in range(8, 17):
        gs = [rand_adj(n, p) for p in (.1,.3,.5,.7,.9) for _ in range(40)] + [rand_threshold(n) for _ in range(80)]
        for A in gs:   # also perturb threshold graphs by one edge
            B = [r[:] for r in A]; a_, b_ = rng.choice(n, 2, replace=False)
            B[a_][b_] ^= 1; B[b_][a_] ^= 1
            for X in (A, B):
                r = S.threshold(np.array(X, dtype=np.int8)); e = is_threshold_ind(X)
                cnt += 1; nt += e
                if r != e: bad += 1
    check(bad == 0, f'threshold disagreements {bad}/{cnt}')
    log(f'  graphs {cnt} (threshold {nt}), disagreements {bad}')

# ---------- T3: exhaustive ground truth n<=7 ----------
def exhaustive(n):
    """per k: max gap overall, max strict (<-1e-9), max strict non-threshold, with a witness; vectorised, chunked."""
    E = edges(n); ne = len(E)
    quads = list(itertools.combinations(range(n), 4))
    best = {k: [-np.inf, -np.inf, -np.inf] for k in range(1, n+1)}
    wit = {k: [None]*3 for k in range(1, n+1)}
    tri = np.array([k*(k+1)//2 for k in range(1, n+1)])
    CH = 1 << 17
    for s in range(0, 1 << ne, CH):
        masks = np.arange(s, min(s + CH, 1 << ne), dtype=np.int64)
        N = len(masks)
        A = np.zeros((N, n, n))
        for i, (a, b) in enumerate(E):
            bit = ((masks >> i) & 1).astype(float)
            A[:, a, b] = bit; A[:, b, a] = bit
        deg = A.sum(2); L = -A.copy()
        L[:, np.arange(n), np.arange(n)] = deg
        w = np.linalg.eigvalsh(L)[:, ::-1]
        m = deg.sum(1) / 2
        gap = np.cumsum(w, 1) - m[:, None] - tri[None, :]       # (N, n) for k=1..n
        thr = np.ones(N, bool)
        for q in quads:
            sub = A[:, q][:, :, q]; d = sub.sum(2); ds = np.sort(d, 1); e = d.sum(1) / 2
            bad = ((e == 2) & (ds[:, 0] == 1) & (ds[:, 3] == 1)) | ((e == 3) & (ds[:, 0] == 1) & (ds[:, 1] == 1) & (ds[:, 2] == 2) & (ds[:, 3] == 2)) | ((e == 4) & (ds[:, 0] == 2) & (ds[:, 3] == 2))
            thr &= ~bad
        for k in range(1, n+1):
            g = gap[:, k-1]
            for h, sel in enumerate([np.ones(N, bool), g < -1e-9, (g < -1e-9) & ~thr]):
                if sel.any():
                    j = np.flatnonzero(sel)[np.argmax(g[sel])]
                    if g[j] > best[k][h]:
                        best[k][h] = float(g[j]); wit[k][h] = hex(int(masks[j]))
    return best, wit

def t3():
    log(el(), 'T3 exhaustive truth (n<=7 labeled) vs search.run winners')
    summary = {}
    for n in range(4, 8):
        t = time.time()
        best, wit = exhaustive(n)
        log(f'  n={n} exhaustive done {time.time()-t:.1f}s')
        # also verify exhaustive max gaps never positive (Brouwer holds) -- sanity of oracle
        check(max(best[k][0] for k in best) < 1e-9, f'oracle found positive gap n={n}')
        r = S.run(n, 781277, 450, 5)
        check(r['positive'] == 0, f'run positive n={n}')
        check(r['tested'] == 4*450*n*5, f'tested count n={n}')
        labels = ['best', 'strict', 'non_threshold_strict']
        for h, lab in enumerate(labels):
            got = {w['k']: w for w in r[lab]}
            for k in range(1, n+1):
                truth = best[k][h]
                if truth == -np.inf:
                    check(k not in got, f'n={n} {lab} k={k}: search has record, oracle none'); continue
                if k not in got:
                    check(False, f'n={n} {lab} k={k}: search missing; truth {truth:.6f}'); continue
                w = got[k]
                # validate record against independent recomputation
                A = dec(n, w['graph']); g = gap_scipy(A, k)
                check(abs(g - w['gap']) < 1e-9, f'n={n} {lab} k={k} recorded gap {w["gap"]} vs recomputed {g}')
                check(w['m'] == sum(map(sum, A))//2, f'n={n} {lab} k={k} m')
                check(w['degrees'] == sorted((sum(r_) for r_ in A), reverse=True), f'n={n} {lab} k={k} degrees')
                check(w['threshold'] == is_threshold_ind(A), f'n={n} {lab} k={k} threshold flag')
                if h >= 1: check(w['gap'] < -1e-9, f'n={n} {lab} k={k} not strict')
                if h == 2: check(not w['threshold'], f'n={n} {lab} k={k} threshold in nonthreshold list')
                # score compared with oracle: tolerate 1e-9 for ties (h=0 near zero)
                diff = truth - w['gap']
                summary[(n, lab, k)] = diff
                if diff > 1e-9:
                    log(f'  NOTE n={n} {lab} k={k}: search {w["gap"]:.9f} < exhaustive {truth:.9f} (miss {diff:.3g}) witness {wit[k][h]}')
                if diff < -1e-9:
                    check(False, f'n={n} {lab} k={k}: search BEATS exhaustive ({w["gap"]} > {truth}) oracle bug or search bug')
    misses = sum(1 for v in summary.values() if v > 1e-9)
    log(f'  comparisons {len(summary)}, search misses vs exhaustive {misses}')

# ---------- T4: determinism + positive-gap abort path ----------
def t4():
    log(el(), 'T4 determinism and counterexample path')
    r1 = S.run(8, 11, 60, 2); r2 = S.run(8, 11, 60, 2)
    check(json.dumps(r1) == json.dumps(r2), 'run not deterministic for fixed seed')
    orig = np.linalg.eigvalsh
    try:
        np.linalg.eigvalsh = lambda x: orig(x) * 1.6      # force fake positive gaps
        try:
            S.run(8, 11, 20, 2); check(False, 'no RuntimeError on forced positive gap')
        except RuntimeError as e:
            log('  forced-positive raises RuntimeError (graph only in exception, nothing written to disk):', str(e)[:80])
    finally:
        np.linalg.eigvalsh = orig

# ---------- T5: saved runs n=11..16 re-verified ----------
def t5():
    log(el(), 'T5 saved runs/*.json: decode, recompute (scipy + mpmath 50 digits), look for near-zero oddities')
    near = []; nrec = 0; nontrivial_ties = []
    for path in sorted((ROOT/'runs').glob('*.json')):
        r = json.loads(path.read_text()); n = r['n']
        check(r['positive'] == 0, f'{path.name} positive != 0')
        check(r['tested'] == 4*r['steps']*n*r['reps'], f'{path.name} tested count {r["tested"]}')
        check(r['tiny'] <= r['tested'], f'{path.name} tiny>tested')
        for lab in ('best', 'strict', 'non_threshold_strict'):
            ks = [w['k'] for w in r[lab]]
            check(ks == sorted(set(ks)), f'{path.name} {lab} k order/dup')
            for w in r[lab]:
                k = w['k']; A = dec(n, w['graph']); nrec += 1
                g = gap_scipy(A, k); gm = gap_mp(A, k)
                check(abs(g - w['gap']) < 1e-9, f'{path.name} {lab} k={k} stored {w["gap"]} vs scipy {g}')
                check(abs(float(gm) - g) < 1e-9, f'{path.name} {lab} k={k} scipy {g} vs mp {float(gm)}')
                check(w['m'] == sum(map(sum, A))//2, f'{path.name} {lab} k={k} m')
                check(w['degrees'] == sorted((sum(x) for x in A), reverse=True), f'{path.name} {lab} k={k} degrees')
                th = is_threshold_ind(A)
                check(w['threshold'] == th, f'{path.name} {lab} k={k} threshold flag stored {w["threshold"]} indep {th}')
                if lab != 'best':
                    check(gm < 0, f'{path.name} {lab} k={k} mp gap not strictly negative ({mp.nstr(gm,5)})')
                    check(w['gap'] < -1e-9, f'{path.name} {lab} k={k} strict list entry gap {w["gap"]}')
                if lab == 'non_threshold_strict': check(not th, f'{path.name} nts k={k} is threshold')
                if lab == 'best' and abs(gm) < mp.mpf('1e-20') and not th:
                    nontrivial_ties.append((n, k, w['graph'], w['degrees']))   # NON-threshold exact equality: suspicious/interesting
                if lab != 'best' and -1e-4 < w['gap'] < 0:
                    near.append((n, lab, k, w['gap'], mp.nstr(gm, 12), w['graph'], th))
                if lab == 'best' and 1e-12 < w['gap'] <= 1e-9:
                    near.append((n, 'best-noise', k, w['gap'], mp.nstr(gm, 6), w['graph'], th))
    log(f'  records recomputed {nrec}')
    log(f'  exact-zero (|gap|<1e-20 mp) NON-threshold best records: {len(nontrivial_ties)}')
    for x in nontrivial_ties: log('    ', x)
    log(f'  near-zero strict (gap in (-1e-4,0)) or noise-level best records: {len(near)}')
    for x in sorted(near): log('    ', x)
    return near

if __name__ == '__main__':
    t1(); t2(); t5(); t4(); t3()
    log(el(), 'DONE failures:', len(FAIL))
    for f in FAIL: log('  -', f)
    (HERE/'audit_run_output.txt').write_text('\n'.join(LOG) + '\n')
    sys.exit(1 if FAIL else 0)
