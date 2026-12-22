"""Sweep m = 2..hi with the orbit-count ILP (orbilp.solve).  Subgroup rows use ceil(n/6) for n proven
(by this sweep, or listed in EXTERNAL if --ext is given), else the best bound this sweep found."""
import sys, time, math
from orbilp import solve
lo, hi = int(sys.argv[1]), int(sys.argv[2])
ext = '--ext' in sys.argv
EXTERNAL = set(range(2, 177)) | {180, 192, 256} if ext else set()   # sonnet-six exhaustive ILP
proven = set(range(1, 7)); lb = {n: 1 for n in range(1, 7)}
import json, os, glob
SIG = {}
if '--sigma' in sys.argv:
    for f in glob.glob('sigma_diag_*.json'):
        for k, v in json.load(open(f)).items(): SIG[int(k)] = max(SIG.get(int(k), 1), v[0])
def sub_bound(n):
    b = -(-n // 6) if (n in proven or n in EXTERNAL) else lb.get(n, 1)
    return max(b, SIG.get(n, 1))
for m in range(7, hi + 1):
    t = time.time()
    val, n, divs, rows, rhs, tags, comp = solve(m, sub_bound=sub_bound)
    need = -(-m // 6) - 1
    ok = val > need + 1e-6
    lb[m] = max(1, math.ceil(val - 1e-6)) if val != math.inf else m
    if ok: proven.add(m)
    if m >= lo:
        print(f'm={m} val={val:.4f} need>{need} {"PROVED" if ok else "FAIL"} complete={comp} rows={len(rows)} t={time.time()-t:.1f}s', flush=True)
