#!/usr/bin/env python3
"""Direct exhaustive count of 3-good partitions of [n], capped. Largest uncovered element first,
memo on the uncovered bitmask; no structural assumptions. Usage: direct_count.py n cap"""
import sys
from functools import lru_cache
sys.setrecursionlimit(1 << 16)
n, cap = int(sys.argv[1]), int(sys.argv[2])
POW = [3 ** k for k in range(20)]
@lru_cache(None)
def f(mask):
    if mask == 0:
        return 1
    x = mask.bit_length(); rest = mask & ~(1 << (x - 1)); tot = 0
    if x in POW:
        tot += f(rest)
    for p in POW:
        if p <= x: continue
        s = p - x
        if s > 2 * x - 3: break
        if s < x and rest >> (s - 1) & 1:
            tot += f(rest & ~(1 << (s - 1)))
        for y in range(min(x - 1, s - 1), 0, -1):
            z = s - y
            if z >= y: break
            if rest >> (y - 1) & 1 and rest >> (z - 1) & 1:
                tot += f(rest & ~(1 << (y - 1)) & ~(1 << (z - 1)))
        if tot >= cap: return cap
    return min(tot, cap)
r = f((1 << n) - 1)
print(n, r if r < cap else f'>={cap}', 'states', f.cache_info().currsize, flush=True)
