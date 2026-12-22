#!/usr/bin/env python3
"""Direct checks of Lemma 1 (balanced [-l,l]) and Lemma 5 (sigma_N properties (i)-(iii))."""
import sys
from construct import balanced_interval, sigma_delta
L = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
for l in range(0, L):
    if l % 3 == 2: continue
    ps = balanced_interval(l); flat = [x for p in ps for x in p]
    assert sorted(flat) == list(range(-l, l + 1)), l
    assert all((p == (0,)) or (len(set(p)) == 3 and sum(p) == 0) for p in ps), l
for N in range(1, L, 3):
    K = 2 * N - 2; pairs, dparts = sigma_delta(N)
    flat = sorted(x for p in pairs for x in p)
    assert flat == list(range(1, K + 1)), N                      # fixed-point-free involution of [1,K]
    sums = [a + b for a, b in pairs]; assert len(set(sums)) == len(sums), N          # (i)
    Delta = [2 * N - 2] + [s - (2 * N + 1) for s in sums]
    assert len(set(Delta)) == N, N                                                   # (ii) distinct
    dflat = sorted(x for p in dparts for x in p); assert dflat == sorted(Delta), N    # (ii) decomposition
    assert all((p == (0,)) or (len(set(p)) == 3 and sum(p) == 0) for p in dparts), N  # (ii) balanced
    assert all(abs(d) <= 2 * N - 2 and (d <= 0 or d % 2 == 0) for d in Delta), N      # (iii)
print(f"Lemma 1 ok for l < {L}; Lemma 5 ok for N = 1 mod 3, N < {L}")
