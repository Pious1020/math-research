#!/usr/bin/env python3
"""CEGAR v2 for Meng d=6 (exact):  is there B subset Z_m with 0 in B, |B| <= K = ceil(m/6)-1, hitting every 6-cube?

Master: HiGHS MIP (highspy), columns b_x in {0,1}, b_0 = 1, rows (every row is a NECESSARY condition on a counterexample):
   * D(x) = {x,..,5x}, x in Z_m                       [L1: valid because |B| < m/6]
   * |B ∩ H| >= ceil(h/6) for subgroups H of decided order h  [L2]
   * cube rows: for every 6-cube found avoiding the current B, its sum set (and all unit images)  [definition]
   * sum b <= K
Oracle: cubefind3.c exact DFS; every returned cube is RE-VERIFIED in Python (63 subset sums recomputed).
Symmetry breaking (optional, 'anchor'): WLOG the first nonempty gcd-layer g* of B contains g* itself; cases over g*.
usage: python cegar2.py m proven_file [time_limit_s] [--anchor] [--obj=zero|min] [--seed2]
"""
import sys, os, time, math, random, ctypes, subprocess, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
WORDS = 16

def _lib():
    src = os.path.join(HERE, 'cubefind3.c'); so = os.path.join(HERE, 'libcubefind3.so')
    if (not os.path.exists(so)) or os.path.getmtime(so) < os.path.getmtime(src):
        subprocess.check_call(['cc', '-O2', '-shared', '-fPIC', '-o', so, src])
    lib = ctypes.CDLL(so)
    lib.find_cubes.restype = ctypes.c_int
    lib.find_cubes.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.c_int,
                               ctypes.POINTER(ctypes.c_uint64), ctypes.c_long, ctypes.c_uint64,
                               ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int)]
    return lib
LIB = None

def cube_sums(gens, m):
    s = set()
    for r in range(1, 7):
        for c in itertools.combinations(range(6), r):
            s.add(sum(gens[i] for i in c) % m)
    return s

def find_cubes(m, B, maxout=48, maxnodes=10**11, seed=1):
    """Exact DFS.  Returns (cubes, status); cubes = list of (gens tuple, frozenset of nonempty sums), each VERIFIED."""
    global LIB
    if LIB is None: LIB = _lib()
    bm = 0
    for b in B: bm |= 1 << b
    nw = (m + 63) // 64
    arr = (ctypes.c_uint64 * nw)(*[(bm >> (64 * i)) & ((1 << 64) - 1) for i in range(nw)])
    buf = (ctypes.c_uint64 * (WORDS * maxout))()
    gb = (ctypes.c_int * (8 * maxout))()
    st = ctypes.c_int(0)
    n = LIB.find_cubes(m, 6, arr, maxout, buf, maxnodes, seed, ctypes.byref(st), gb)
    Bs = set(B)
    out = []
    for i in range(n):
        gens = tuple(gb[i * 8 + j] for j in range(6))
        s = cube_sums(gens, m)
        v = 0
        for j in range(WORDS): v |= buf[i * WORDS + j] << (64 * j)
        bits = set(); k = 0
        while v:
            low = v & -v; bits.add(low.bit_length() - 1); v ^= low
        if s != bits or (s & Bs):
            raise RuntimeError(f"ORACLE BUG: gens={gens} m={m}")
        out.append((gens, frozenset(s)))
    return out, st.value

def units(m):
    return [u for u in range(1, m) if math.gcd(u, m) == 1] or [1]

def divisors(n): return [k for k in range(1, n + 1) if n % k == 0]
def K_of(m): return -(-m // 6) - 1

def diag_row_sets(m):
    seen = set(); rows = []
    for x in range(1, m):
        S = frozenset((j * x) % m for j in range(1, 6))
        if 0 in S: continue
        if S not in seen: seen.add(S); rows.append(S)
    return rows

class Master:
    def __init__(self, m, proven, obj='zero', threads=1, anchor_free=True):
        import highspy
        self.hs = highspy
        self.m = m; K = K_of(m); self.K = K
        h = highspy.Highs()
        h.setOptionValue('output_flag', False)
        h.setOptionValue('threads', threads)
        h.setOptionValue('random_seed', 12345)
        self.h = h
        inf = highspy.kHighsInf
        lb = np.zeros(m); ub = np.ones(m); lb[0] = 1
        cost = np.ones(m) if obj == 'min' else np.zeros(m)
        h.addVars(m, lb, ub)
        h.changeColsCost(m, np.arange(m, dtype=np.int32), cost)
        h.changeColsIntegrality(m, np.arange(m, dtype=np.int32), np.array([highspy.HighsVarType.kInteger] * m))
        self.rows = set()
        self.nrows = 0
        # cardinality
        self._addrow(range(m), -inf, K)
        # subgroup cuts
        for hh in divisors(m):
            if 1 < hh < m and hh in proven:
                need = -(-hh // 6)
                self._addrow(range(0, m, m // hh), need, inf)
        for S in diag_row_sets(m): self.add(S)

    def _addrow(self, idx, lo, hi):
        idx = np.array(list(idx), dtype=np.int32)
        self.h.addRow(lo, hi, len(idx), idx, np.ones(len(idx)))
        self.nrows += 1

    def add(self, S):
        if S in self.rows: return False
        self.rows.add(S)
        self._addrow(sorted(S), 1, self.hs.kHighsInf)
        return True

    def set_bounds(self, fixed0=(), fixed1=()):
        m = self.m
        for x in range(m):
            self.h.changeColBounds(x, 0.0, 1.0)
        self.h.changeColBounds(0, 1.0, 1.0)
        for x in fixed0: self.h.changeColBounds(x, 0.0, 0.0)
        for x in fixed1: self.h.changeColBounds(x, 1.0, 1.0)

    def solve(self, tl):
        self.h.setOptionValue('time_limit', float(max(1.0, tl)))
        self.h.run()
        st = self.h.getModelStatus()
        hs = self.hs
        if st == hs.HighsModelStatus.kInfeasible: return 'INFEASIBLE', None
        if st in (hs.HighsModelStatus.kOptimal,):
            x = np.array(self.h.getSolution().col_value)
            return 'OK', [i for i in range(self.m) if x[i] > 0.5]
        if st == hs.HighsModelStatus.kTimeLimit:
            sol = self.h.getSolution().col_value
            return 'TIMEOUT', None
        return 'OTHER:' + str(st), None

def run(m, proven=(), tl=3000, obj='zero', anchor=False, maxout=48, orbit_cap=None, verbose=True, log=print, seed2=False, threads=1):
    t0 = time.time()
    U = units(m)
    if orbit_cap and len(U) > orbit_cap: U = [1] + random.Random(1).sample(U, orbit_cap - 1)
    M = Master(m, proven, obj, threads)
    if seed2:
        for x in range(1, m):
            for y in range(x, m):
                for a in range(1, 6):
                    b = 6 - a; s = set(); zero = False
                    for i in range(a + 1):
                        for j in range(b + 1):
                            if i == 0 and j == 0: continue
                            t = (i * x + j * y) % m
                            if t == 0: zero = True; break
                            s.add(t)
                        if zero: break
                    if not zero: M.add(frozenset(s))
        if verbose: log(f"  seed2 rows {len(M.rows)}")
    # layers
    cases = [([], [])]
    if anchor:
        cases = []
        layers = {}
        for x in range(1, m): layers.setdefault(math.gcd(x, m), []).append(x)
        gs = sorted(layers)       # divisors < m, increasing
        prev = []
        for g in gs:
            cases.append((list(prev), [g]))
            prev = prev + layers[g]
    seed = 1; it = 0
    for ci, (f0, f1) in enumerate(cases):
        M.set_bounds(f0, f1)
        while True:
            it += 1
            rem = tl - (time.time() - t0)
            if rem <= 0: return ('TIMEOUT', None, it)
            st, B = M.solve(rem)
            if st == 'INFEASIBLE':
                if verbose: log(f"  case {ci+1}/{len(cases)} anchor={f1} infeasible after {it} its, rows={len(M.rows)}, {time.time()-t0:.1f}s")
                break
            if st != 'OK':
                if verbose: log(f"  master status {st} ({time.time()-t0:.1f}s)")
                return ('TIMEOUT', None, it)
            cubes, _ = find_cubes(m, B, maxout=maxout, seed=seed); seed += 1
            if not cubes:
                return ('COUNTEREXAMPLE', B, it)
            new = 0
            for gens, S in cubes:
                seen = set()
                for u in U:
                    img = frozenset((u * x) % m for x in S)
                    if img in seen: continue
                    seen.add(img)
                    if M.add(img): new += 1
            if verbose and it % 10 == 1:
                log(f"  it={it} case={ci+1} |B|={len(B)} rows={len(M.rows)} (+{new}) t={time.time()-t0:.1f}s")
    return ('NONE', None, it)

if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    m = int(args[0]); pf = args[1]
    tl = float(args[2]) if len(args) > 2 else 3000
    proven = set(int(l.split()[0]) for l in open(pf) if l.strip() and not l.startswith('#'))
    obj = 'min' if '--obj=min' in sys.argv else 'zero'
    t = time.time()
    r = run(m, proven, tl, obj=obj, anchor='--anchor' in sys.argv, seed2='--seed2' in sys.argv)
    print(f"m={m} {r[0]} iters={r[2]} ({time.time()-t:.1f}s)" + (f" B={r[1]}" if r[0] == 'COUNTEREXAMPLE' else ''), flush=True)
