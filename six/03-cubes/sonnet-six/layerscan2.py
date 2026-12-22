#!/usr/bin/env python3
"""Scan all 2-adic layer sets A_T = {x in Z_{2^n}, x != 0 : v_2(x) in T}, T subset of {0..n-1}: which are 6-cube-free?
Reports the best density and compares with 5/6.   usage: layerscan2.py n"""
import sys, time, cegar
def v2(x, n):
    if x == 0: return n
    k = 0
    while x % 2 == 0: x //= 2; k += 1
    return k
n = int(sys.argv[1]); m = 2**n
val = [v2(x, n) for x in range(m)]
best = []
t0 = time.time()
for T in range(1, 1 << n):
    # density of A_T
    size = sum(1 << (n - 1 - k) for k in range(n) if (T >> k) & 1)
    if 6 * size <= 5 * m - 6 * 0 and 6 * size < 5 * m - m:   # skip clearly low-density (below 5/6 - 1/6)
        continue
    if 6 * size < 4 * m: continue
    B = [x for x in range(m) if x == 0 or not (T >> val[x]) & 1]
    c, st = cegar.find_cubes(m, 6, B, maxout=1, maxnodes=10**11)
    if not c and st == 0:
        best.append((size, T))
best.sort(reverse=True)
print(f"n={n}: m={m}, 5m/6={5*m/6:.2f}; time {time.time()-t0:.1f}s; top cube-free layer sets (|A|, layers T):")
for size, T in best[:8]:
    print(f"  |A|={size} ({size/m:.4f}) T={[k for k in range(n) if (T>>k)&1]}  {'> 5m/6 !!!' if 6*size > 5*m else ''}")
