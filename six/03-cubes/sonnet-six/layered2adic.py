#!/usr/bin/env python3
"""A_n = {x in Z_{2^n}, x != 0 : v_2(x) in {0,1,3,5,7,...}};  B_n = complement = {0} U {v_2(x) even >= 2}.
|B_n| = ceil(2^n/6).  Check that A_n has no 6-cube (exact DFS, cubefind.c) -- i.e. B_n hits all 6-tuples.
usage: layered2adic.py n [d]"""
import sys, time, cegar
def v2(x, n):
    if x == 0: return n
    k = 0
    while x % 2 == 0: x //= 2; k += 1
    return k
def B_layered(n):
    return [x for x in range(2**n) if x == 0 or (v2(x, n) % 2 == 0 and v2(x, n) >= 2)]
if __name__ == '__main__':
    n = int(sys.argv[1]); d = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    m = 2**n
    B = B_layered(n)
    t = time.time()
    c, st = cegar.find_cubes(m, d, B, maxout=1, maxnodes=10**12)
    print(f"n={n} m={m} |B|={len(B)} ceil(m/6)={-(-m//6)} d={d}: cubes found={len(c)} status={st} (0=exhausted) {time.time()-t:.1f}s")
