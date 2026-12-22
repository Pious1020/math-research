#!/usr/bin/env python3
"""Checks for the certificate-light replacements proposed in REVIEW.md (stdlib only).

Nothing is imported from count.py, verify_counts.py, construct.py or opus-count-review.
Every construction below is written from the text of REVIEW.md and evaluated at concrete
powers of three; each output is checked as an honest partition of [n] into admissible blocks
and the three (or more) outputs are checked pairwise distinct.

  python3 -I final_checks.py
"""
import time
from itertools import combinations

if not __debug__:
    raise SystemExit('run without -O')
T0 = time.time()


def is_pow3(x):
    if x < 1:
        return False
    while x % 3 == 0:
        x //= 3
    return x == 1


def check_partition(parts, n):
    seen = set()
    for b in parts:
        assert 1 <= len(b) <= 3 and len(set(b)) == len(b), b
        assert is_pow3(sum(b)), (b, sum(b))
        for x in b:
            assert 1 <= x <= n and x not in seen, (n, x, b)
            seen.add(x)
    assert len(seen) == n, (n, len(seen))


def canon(parts):
    return frozenset(frozenset(b) for b in parts)


def distinct_valid(sols, n, need=3):
    for p in sols:
        check_partition(p, n)
    assert len({canon(p) for p in sols}) == len(sols) >= need, (n, len(sols))


# ---------------------------------------------------------------- L1 and Sec.3 (from the text)
def L1(ell):
    k, r = divmod(ell, 3)
    assert r != 2
    A = [(-3 * k + i, 1 + i, 3 * k - 1 - 2 * i) for i in range(k)]
    B = [(-2 * k + i, -k + i, 3 * k - 2 * i) for i in range(k)]
    return A, B, [(0,)] if r == 0 else [(-ell, 0, ell)]


def three_balanced(ell):
    A, B, X = L1(ell)
    k = ell // 3
    r = k // 3
    assert k >= 3
    if k % 3 == 0:
        old, new = [B[0], B[r], B[2 * r]], [(-6 * r, -r, 7 * r), (-5 * r, -4 * r, 9 * r), (-3 * r, -2 * r, 5 * r)]
    elif k % 3 == 1:
        old = [A[0], B[r + 1], A[2 * r + 1]]
        new = [(-9 * r - 3, 2 * r + 2, 7 * r + 1), (-7 * r - 2, -2 * r, 9 * r + 2), (-5 * r - 1, 1, 5 * r)]
    elif k == 5:
        old, new = [A[0], B[2], A[3], B[4]], [(-15, 7, 8), (-12, 1, 11), (-8, -6, 14), (-3, -1, 4)]
    else:
        old = [A[r], B[2 * r + 2], B[3 * r + 1]]
        new = [(-8 * r - 6, 3 * r + 4, 5 * r + 2), (-4 * r - 2, -3 * r - 3, 7 * r + 5), (-r, -1, r + 1)]
    base = A + B + X
    third = [b for b in base if b not in old] + new
    return [base, [tuple(-x for x in b) for b in base], third]


def shift(parts, c):
    return [tuple(c + x for x in b) for b in parts]


# ---------------------------------------------------------------- the switch lemma (upper half)
def reflect(a, P):
    return [(y, P - y) for y in range(a + 1, (P + 1) // 2)]


def switched(pi, a, P, B, C):
    """pi partition of [a]; B in pi; C subset of B, |C|<=2, |B-C|<=2, a < sum C <= (P-1)/2."""
    y = sum(C)
    assert B in pi and set(C) <= set(B) and 1 <= len(C) <= 2 and len(B) - len(C) <= 2
    assert a < y <= (P - 1) // 2
    rest = tuple(x for x in B if x not in C)
    out = [b for b in pi if b != B] + [tuple(C) + (P - y,), rest + (y,)]
    out += [p for p in reflect(a, P) if p[0] != y]
    return out


def all_switches(pi, a, P):
    h = (P - 1) // 2
    res = []
    for B in pi:
        for r in (1, 2):
            for C in combinations(B, r):
                if len(B) - r <= 2 and a < sum(C) <= h:
                    res.append(switched(pi, a, P, B, C))
    return res


# one hand-checkable partition of [a] for each short a (a=9 handled separately)
PI_SMALL = {
    4: [(1,), (2, 3, 4)],
    6: [(1, 2), (3, 6), (4, 5)],
    7: [(1,), (2, 7), (3, 6), (4, 5)],
    8: [(1, 8), (2, 7), (3, 6), (4, 5)],
    10: [(1,), (2, 7), (3, 6), (4, 5), (8, 9, 10)],
    11: [(1, 8), (2, 7), (3,), (4, 5), (6, 10, 11), (9,)],
    12: [(1, 2), (3,), (4, 5), (6, 10, 11), (7, 8, 12), (9,)],
    13: [(1,), (2, 3, 4), (5, 9, 13), (6, 10, 11), (7, 8, 12)],
    14: [(1, 2), (3,), (4, 5), (6, 10, 11), (7, 8, 12), (9,), (13, 14)],
}


def short_a9(P):
    """Three explicit partitions of [P-10]."""
    E = reflect(10, P)  # pairs {y,P-y}, 11 <= y <= (P-1)/2
    pi9 = [(1, 8), (2, 7), (3, 6), (4, 5), (9,)]
    return [pi9 + [(10, P - 10)] + E,
            [(3, 7, P - 10), (8, 9, 10), (1, 2, 6), (4, 5)] + E,
            [(4, 6, P - 10), (8, 9, 10), (1, 3, 5), (2, 7)] + E]


cnt = 0
for P in (81, 243, 729, 2187, 6561):
    for a, pi in PI_SMALL.items():
        check_partition(pi, a)
        n = P - 1 - a
        sols = [pi + reflect(a, P)] + all_switches(pi, a, P)
        distinct_valid(sols, n)
        cnt += 1
    distinct_valid(short_a9(P), P - 10)
    cnt += 1
print(f'1  upper a<=14 (switch lemma, a=9 by 3 witnesses): {cnt} (a,P) cases pass')


# ---------------------------------------------------------------- near rows
def base(ap):
    return {0: [], 1: [(1,)], 2: [(1, 2)], 3: [(1, 2), (3,)], 5: [(1, 2), (3,), (4, 5)]}[ap]


def std_upper(R, ap):
    """Sec.1 partition of [R-1-ap]: base(ap) plus ordinary pairs."""
    return base(ap) + [(s, R - s) for s in range(ap + 1, (R + 1) // 2)]


def std_lower(R, j):
    """Sec.2 partition of [R+j], j in {1,2,3,5}."""
    if j == 1:
        return [(R - 1, R, R + 1), (1,)] + [(s, R - s) for s in range(2, (R + 1) // 2)]
    if j == 2:
        return [(R + 1, R + 2, R - 3), (R,), (1, R - 1), (2, R - 2), (3,)] + \
               [(s, R - s) for s in range(4, (R + 1) // 2)]
    if j == 3:
        return [(R + 1, R + 2, R - 3), (R + 3, R - 1, R - 2), (R,), (1, 2), (3,)] + \
               [(s, R - s) for s in range(4, (R + 1) // 2)]
    assert j == 5
    return [(R + 4, R + 5, R - 9), (R + 1, R + 2, R - 3), (R + 3, R - 1, R - 2), (R,), (1, 2), (3,), (9,)] + \
           [(s, R - s) for s in range(4, 9)] + [(s, R - s) for s in range(10, (R + 1) // 2)]


def near_witnesses(q, R, P):
    """The three displayed witnesses for q=0 and q=3 (from the certificate, printed in REVIEW.md)."""
    m = P - R
    if q == 0:
        W = [[(m - 3, R + 3), (R - 3, 3), (m - 2, R + 2), (R - 2, 2), (m - 1, R + 1), (R - 1, 1), (R,)],
             [(m - 3, R + 3), (R - 3, 3), (m - 2, 1, R + 1), (R - 2, R, R + 2), (m - 1, R - 1, 2)],
             [(m - 3, R + 3), (R - 3, 1, 2), (m - 2, R + 2), (R - 2, m - 1, 3), (R - 1, R, R + 1)]]
        c = 3
    else:
        W = [[(m - 6, R + 6), (R - 6, 6), (m - 5, R + 1, 4), (R - 5, R + 2, R + 3), (m - 4, R - 1, 5),
              (R - 4, R, R + 4), (R - 3, R - 2, R + 5), (1, 2), (3,)],
             [(m - 6, R + 6), (R - 6, 6), (m - 5, R + 5), (R - 5, 5), (m - 4, R + 4), (R - 4, 4),
              (R - 3, R + 1, R + 2), (R - 2, R - 1, R + 3), (R,), (1, 2), (3,)],
             [(m - 6, R + 6), (R - 6, R + 1, R + 5), (m - 5, R, 5), (R - 5, R + 2, R + 3), (m - 4, R - 2, 6),
              (R - 4, 4), (R - 3, R - 1, R + 4), (1, 2), (3,)]]
        c = 6
    E = [(x, R - x) for x in range(c + 1, (R + 1) // 2)] + [(x, P - x) for x in range(R + c + 1, (P + 1) // 2)]
    return [w + E for w in W]


stats = {}
for R in (27, 81, 243, 729, 2187):
    for P in (3 * R, 9 * R, 27 * R):
        if P > 3 ** 10:
            continue
        for q in (-6, -4, -3, -2, -1, 0, 1, 2, 3, 5):
            a = R + q
            n = P - 1 - a
            if q < 0:                                   # switch at y = R with B = {s, R-s}, s = 10, 11
                pi = std_upper(R, -q - 1)
                check_partition(pi, a)
                sols = [pi + reflect(a, P)] + [switched(pi, a, P, (s, R - s), (s, R - s)) for s in (10, 11)]
                how = 'switch y=R'
            elif q == 0 or (q == 3 and P == 3 * R):     # displayed witnesses
                sols = near_witnesses(q, R, P)
                how = 'witness'
            elif P >= 9 * R:                            # switch inside the 3R-triple containing R+1
                pi = std_lower(R, q)
                check_partition(pi, a)
                B = next(b for b in pi if R + 1 in b)
                sols = [pi + reflect(a, P)] + [switched(pi, a, P, B, C) for C in combinations(B, 2)]
                how = 'switch 3R-triple'
            else:                                       # P = 3R, q in {1,2,5}: [q] + (R + [-l,l])
                assert P == 3 * R and q in (1, 2, 5)
                ell = R - 1 - q
                assert n == R + ell and ell % 3 != 2 and ell >= 9
                sols = [base(q) + shift(bp, R) for bp in three_balanced(ell)]  # base(q) partitions [q]
                how = 'GN(c) + Sec.3'
            distinct_valid(sols, n)
            stats[how] = stats.get(how, 0) + 1
print('2  near rows at concrete (R,P):', stats)


# ---------------------------------------------------------------- low rows: f(T+j) >= f(T-1-j)
def first_partitions(n, k=3):
    """First k partitions of [n] by largest-first DFS (only used for n <= 22)."""
    out = []

    def rec(S, acc):
        if len(out) >= k:
            return
        if not S:
            out.append(list(acc))
            return
        x = S[-1]
        rest = S[:-1]
        for r in (0, 1, 2):
            for Y in combinations(rest, r):
                if is_pow3(x + sum(Y)):
                    rec([z for z in rest if z not in Y], acc + [tuple(sorted(Y + (x,)))])
    rec(list(range(1, n + 1)), [])
    return out


cnt = 0
for T in (27, 81, 243, 729, 2187, 6561):
    for j in (4, 6, 7):
        m = T - 1 - j
        if T == 27:
            lows = first_partitions(m)
        else:                                            # m = T-1-j is 'upper half' at level T with a = j
            pi = PI_SMALL[j]
            lows = [pi + reflect(j, T)] + all_switches(pi, j, T)
        A, B, X = L1(j)
        sols = [p + shift(A + B + X, T) for p in lows]
        distinct_valid(sols, T + j)
        cnt += 1
print(f'3  lower j in (4,6,7) via [T-1-j] + L1(T+[-j,j]): {cnt} (T,j) cases pass')


# ---------------------------------------------------------------- coverage of the revised case split
EXC_OFF = {-6, -4, -3, -2, -1, 0, 1, 2, 3, 5}


def exceptional(a):
    """a in the classification's f<=2 list (a>=1)."""
    if a <= 14:
        return a not in ()  # every 1<=a<=14 has f(a)<=2
    R = 27
    while R <= a + 6:
        if a - R in EXC_OFF:
            return True
        R *= 3
    return False


def method(n):
    T = 1
    while 3 * T <= n:
        T *= 3
    P = 3 * T
    if 2 * n > P:
        a = P - 1 - n
        if a in (0, 1, 2, 3, 5):
            return 'S1-exact'
        if a <= 14:
            return 'switch-small' if a != 9 else 'witness-a9'
        if not exceptional(a):
            return 'reflect'
        R = 27
        while a - R not in EXC_OFF:
            R *= 3
        assert R <= T and P >= 3 * R
        q = a - R
        if q < 0:
            return 'switch y=R'
        if q == 0 or (q == 3 and P == 3 * R):
            return 'witness-near'
        return 'switch 3R-triple' if P >= 9 * R else 'GN(c)+S3'
    j = n - T
    if j in (0, 1, 2, 3, 5):
        return 'S2-exact'
    if j in (4, 6, 7):
        assert not exceptional(T - 1 - j)
        return 'low-reduction'
    if j % 3 != 2:
        return 'S3'
    return 'hard (unchanged)'


from collections import Counter
NMAX = 3 ** 11
hist = Counter(method(n) for n in range(27, NMAX))
print(f'4  every 27<=n<{NMAX} gets a method:', dict(hist))
print(f'ALL FINAL CHECKS PASS ({time.time() - T0:.1f}s)')
