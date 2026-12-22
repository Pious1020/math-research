#!/usr/bin/env python3
"""Meng's Conjecture 3 (diagonal version) is false for d=6, N=96 -- independent plain-Python check.
A = {x in Z_96 : x mod 32 not in {0,4,12,20,28}}.  |A| = 81 > 5*96/6 = 80, and no D_5(x) = {x,2x,3x,4x,5x} lies in A.
(A contains 6-cubes, so this is NOT a counterexample to Conjecture 2.)"""
from itertools import combinations_with_replacement
N, Bm = 96, {0, 4, 12, 20, 28}
A = {x for x in range(N) if x % 32 not in Bm}
assert len(A) == 81 and 6 * len(A) > 5 * N
for x in range(N):                                   # all diagonals (x=0 included) meet the complement
    assert any((j * x) % N not in A for j in range(1, 6)), x
print("N=96: |A| =", len(A), "> 80 and no {x,2x,3x,4x,5x} inside A  =>  Conjecture 3 (d=6) fails at N=96")
# a 6-cube inside A (so Conjecture 2 is not contradicted): search small multisets
def sums(t):
    return {sum(t[i] for i in range(6) if m >> i & 1) % N for m in range(1, 64)}
found = None
for t in combinations_with_replacement(range(1, 9), 6):
    if sums(t) <= A: found = t; break
print("6-cube inside A (all 63 nonempty subset sums in A):", found, "sums:", sorted(sums(found)))
