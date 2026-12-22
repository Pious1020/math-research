#!/usr/bin/env python3
"""Independent enumerator: list all admissible subsets of [n] (size<=3, sum=3^k), then
enumerate exact covers by smallest-uncovered-element branching. Usage: enum_exactcover.py n [list]"""
import sys, itertools
def is_pow3(x):
    if x < 1: return False
    while x % 3 == 0: x //= 3
    return x == 1
def admissible(n):
    S = []
    for r in (1, 2, 3):
        for c in itertools.combinations(range(1, n + 1), r):
            if is_pow3(sum(c)): S.append(c)
    return S
def covers(n):
    by_min = {}
    for s in admissible(n): by_min.setdefault(min(s), []).append(s)
    out, used, cur = [], [False] * (n + 2), []
    def rec():
        x = next((i for i in range(1, n + 1) if not used[i]), None)
        if x is None: out.append(list(cur)); return
        for s in by_min.get(x, []):
            if all(not used[y] for y in s):
                for y in s: used[y] = True
                cur.append(s); rec(); cur.pop()
                for y in s: used[y] = False
    rec(); return out
n = int(sys.argv[1]); res = covers(n)
print(n, len(res))
if len(sys.argv) > 2:
    for p in res: print("  ", p)
