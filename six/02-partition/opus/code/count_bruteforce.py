#!/usr/bin/env python3
"""Exhaustive count of 3-good partitions of [n] (independent of the construction).

Always place the largest uncovered element x: as singleton (x = 3^k), in a pair {y, x},
or in a triple {z, y, x} (z < y < x), all with sum a power of 3.  Memoized on the
bitmask of uncovered elements.  Usage: python3 count_bruteforce.py NMAX
"""
import sys
from functools import lru_cache

POW3 = [3 ** k for k in range(40)]
POW3SET = set(POW3)


def count(n):
    @lru_cache(maxsize=None)
    def f(mask):
        if mask == 0:
            return 1
        x = mask.bit_length()            # largest uncovered element (bit x-1)
        rest = mask & ~(1 << (x - 1))
        total = 0
        if x in POW3SET:
            total += f(rest)
        for p in POW3:
            if p <= x:
                continue
            y = p - x                    # pair {y, x}
            if 1 <= y < x and rest >> (y - 1) & 1:
                total += f(rest & ~(1 << (y - 1)))
            s = p - x                    # triple {z, y, x}, z < y < x, y + z = s
            if s > (x - 1) + (x - 2):    # no pair or triple possible for larger p
                break
            for y in range(min(x - 1, s - 1), 0, -1):
                z = s - y
                if z >= y:
                    break
                if rest >> (y - 1) & 1 and rest >> (z - 1) & 1:
                    total += f(rest & ~(1 << (y - 1)) & ~(1 << (z - 1)))
        return total

    return f((1 << n) - 1)


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    for n in range(1, nmax + 1):
        print(n, count(n), flush=True)
