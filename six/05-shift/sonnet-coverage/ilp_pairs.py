"""Find cores (A,B) with I(B)=k*I(A) and the gcd/parity conditions (2) of proof.md for a given (h,k)
inside a smooth universe: primes <= P, exponents <= E, every sigma(p^e) P-smooth.
Mixed-integer program (scipy/HiGHS).  Every answer is re-verified in exact integers by check_pair().
"""
import sys, math, json, time
from functools import lru_cache
from math import gcd, log
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
from sympy import primerange, factorint

def sigma_pp(p, e):
    return (p**(e+1)-1)//(p-1)

def check_pair(A, B, h, k):
    """Exact check of condition (2): A*sigma(B)=k*B*sigma(A), g|h, gcd(H,ab)=1, H=b-a mod 2."""
    from sympy import divisor_sigma
    if A*int(divisor_sigma(B)) != k*B*int(divisor_sigma(A)): return False
    g = gcd(A, B)
    if h % g: return False
    a, b, H = A//g, B//g, h//g
    return gcd(H, a*b) == 1 and (H-(b-a)) % 2 == 0

def emax(p, E):
    return E if p < 50 else 30 if p < 300 else 10 if p < 2000 else 4

class Universe:
    def __init__(self, P, E, extra_smooth=None):
        self.P, self.E = P, E
        self.S = list(primerange(2, P+1))
        self.idx = {p: i for i, p in enumerate(self.S)}
        self.items = {}   # p -> list of (e, vec) incl. e=0 with zero vec
        for p in self.S:
            lst = [(0, np.zeros(len(self.S), dtype=int))]
            for e in range(1, emax(p, E)+1):
                s = sigma_pp(p, e)
                f = factorint(s, limit=P+1)
                ok = True; v = np.zeros(len(self.S), dtype=int)
                for q, m in f.items():
                    if q not in self.idx: ok = False; break
                    v[self.idx[q]] += m
                if not ok: continue
                v[self.idx[p]] -= e
                lst.append((e, v))
            self.items[p] = lst

def combos(p, lst, h):
    """allowed (alpha,beta) exponent pairs at prime p, see report section 2."""
    s = 0
    hh = h
    while hh % p == 0: hh //= p; s += 1
    exps = [e for e, _ in lst]
    out = []
    for al in exps:
        for be in exps:
            m = min(al, be)
            if m > s: continue
            if p == 2:
                if m < s:
                    if al == be: out.append((al, be))
                else:
                    if al != be: out.append((al, be))
            else:
                if m < s:
                    if al == be: out.append((al, be))
                else:
                    out.append((al, be))
    return out

def solve(U, h, k, timelimit=60, minimize='size', forbid=(), extra=None):
    S = U.S
    nS = len(S)
    cols = []   # (p, al, be)
    cost = []
    for p in S:
        d = dict(U.items[p])
        for (al, be) in combos(p, U.items[p], h):
            cols.append((p, al, be))
            cost.append(log(p)*(al+be))
    n = len(cols)
    # equality constraints: per prime q (valuation) + per prime p (one combo)
    M = lil_matrix((nS+nS, n))
    lo = np.zeros(2*nS); hi = np.zeros(2*nS)
    kv = factorint(k)
    for q in kv:
        if q not in U.idx: return None
    for i, (p, al, be) in enumerate(cols):
        d = dict(U.items[p])
        vec = d[be] - d[al]
        nz = np.nonzero(vec)[0]
        for j in nz: M[j, i] = vec[j]
        M[nS+U.idx[p], i] = 1
    for q in S:
        t = kv.get(q, 0)
        lo[U.idx[q]] = hi[U.idx[q]] = t
    for j in range(nS):
        lo[nS+j] = hi[nS+j] = 1
    cons = [LinearConstraint(M.tocsr(), lo, hi)]
    for bad in forbid:  # forbid listed (A,B) solutions: sum of chosen y in bad < number of primes
        pass
    res = milp(c=np.array(cost), constraints=cons, integrality=np.ones(n), bounds=Bounds(0, 1),
               options={'time_limit': timelimit, 'disp': False})
    if res.status not in (0, 1) or res.x is None: return ('infeasible' if res.status == 2 else 'timeout', None)
    x = np.round(res.x).astype(int)
    A = B = 1
    for i, (p, al, be) in enumerate(cols):
        if x[i]:
            A *= p**al; B *= p**be
    return ('ok', (A, B))

if __name__ == '__main__':
    P = int(sys.argv[1]); E = int(sys.argv[2]); k = int(sys.argv[3])
    hs = [int(x) for x in sys.argv[4].split(',')]
    U = Universe(P, E)
    print('universe', len(U.S), 'primes; items', sum(len(v) for v in U.items.values()))
    for h in hs:
        t = time.time()
        r = solve(U, h, k)
        print(h, k, r, 'ok' if r and r[0] == 'ok' and check_pair(*r[1], h, k) else '', round(time.time()-t, 1), flush=True)
