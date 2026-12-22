#!/usr/bin/env python3
"""min(count, 3) of 3-good partitions of [n], exhaustive DFS (largest uncovered element first),
memoized on the uncovered-set bitmask. Prints n with count <= 2. Usage: count_capped.py A B"""
import sys
from functools import lru_cache
POW3 = [3 ** k for k in range(40)]; POW3SET = set(POW3)
def capped(n, cap=3):
    @lru_cache(maxsize=None)
    def f(mask):
        if mask == 0: return 1
        x = mask.bit_length(); rest = mask & ~(1 << (x - 1)); tot = 0
        if x in POW3SET:
            tot += f(rest)
            if tot >= cap: return cap
        for p in POW3:
            if p <= x: continue
            s = p - x
            if s > 2 * x - 3: break
            if s < x and rest >> (s - 1) & 1:
                tot += f(rest & ~(1 << (s - 1)))
                if tot >= cap: return cap
            for y in range(min(x - 1, s - 1), 0, -1):
                z = s - y
                if z >= y: break
                if rest >> (y - 1) & 1 and rest >> (z - 1) & 1:
                    tot += f(rest & ~(1 << (y - 1)) & ~(1 << (z - 1)))
                    if tot >= cap: return cap
        return tot
    r = f((1 << n) - 1); f.cache_clear(); return r
a, b = int(sys.argv[1]), int(sys.argv[2])
for n in range(a, b + 1):
    c = capped(n)
    print(n, c if c < 3 else ">=3", flush=True)
