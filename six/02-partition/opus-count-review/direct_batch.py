#!/usr/bin/env python3
"""Uncapped direct exhaustive counts near powers of three (no structural assumptions).
Largest uncovered element first, memo on the uncovered bitmask. Usage: direct_batch.py P"""
import sys, time
from functools import lru_cache
sys.setrecursionlimit(1 << 16)
POW = [3 ** k for k in range(25)]
def count(n):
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
        return tot
    return f((1 << n) - 1), f.cache_info().currsize
P = int(sys.argv[1])
for n in [P - 1 - a for a in range(0, 15)] + [P + j for j in range(0, 9)]:
    t = time.time(); c, st = count(n)
    print(n, 'a=%d' % (P - 1 - n) if n < P else 'j=%d' % (n - P), c, 'states', st, '%.1fs' % (time.time() - t), flush=True)
