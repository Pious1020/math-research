import sys, time, math
from symlp import solve
lo, hi = int(sys.argv[1]), int(sys.argv[2])
proven = set(range(1, 6))  # trivially: tau(n)>=1 >= n/6 for n<=6 (0 in B)
proven.add(6)
lb = {n: 1 for n in range(1, 7)}
def sub_bound(n):
    if n in proven: return -(-n // 6)
    return lb.get(n, 1)
for m in range(2, hi + 1):
    t = time.time()
    val, w, divs, rows, rhs, tags, complete = solve(m, sub_bound=sub_bound, maxnodes=2_000_000_000)
    need = -(-m // 6) - 1
    ok = val > need + 1e-7
    lb[m] = max(1, math.ceil(val - 1e-7))
    if ok: proven.add(m)
    if m >= lo:
        print(f'm={m} LP={val:.5f} need>{need} {"PROVED" if ok else "FAIL"} complete={complete} rows={len(rows)} t={time.time()-t:.1f}s', flush=True)
