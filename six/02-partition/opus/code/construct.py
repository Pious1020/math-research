#!/usr/bin/env python3
"""Explicit 3-good partition of [n] = {1..n} for every n >= 1.

A part is admissible if it has <= 3 elements and its sum is 3^k (k >= 0).
Recursion = the one described in Bhattacharjee-Bhattacharya, "Partitioning
{1,...,n} into parts of size at most three whose sums are powers of three"
(Hexagon 2610.00364v1, Oct 2026), re-implemented here from the mathematics
(not from their code); cases (a)-(c) are the reductions of Gurvich-Naumova,
arXiv:2508.00946v3, Sec. 2.  O(n) arithmetic operations per n.

Usage:  python3 construct.py N            -> print partition of [N]
        python3 construct.py --check A B  -> verify all n in [A, B]
"""
import sys

sys.setrecursionlimit(100000)


def level(n):
    """(t, 3^t) with 3^t <= n < 3^(t+1), n >= 1."""
    t, T = 0, 1
    while 3 * T <= n:
        t, T = t + 1, 3 * T
    return t, T


def is_pow3(x):
    if x < 1:
        return False
    while x % 3 == 0:
        x //= 3
    return x == 1


def balanced_interval(l):
    """Partition of [-l, l] into {0} / zero-sum triples (l % 3 != 2). GN Lemma 1, index from 0."""
    assert l >= 0 and l % 3 != 2
    k, r = divmod(l, 3)
    parts = []
    for i in range(k):
        parts.append((-(3 * k - i), 1 + i, 3 * k - 1 - 2 * i))
        parts.append((-(2 * k - i), -(k - i), 3 * k - 2 * i))
    parts.append((0,) if r == 0 else (-l, 0, l))
    return parts


def sigma_delta(N):
    """N % 3 == 1.  Returns (pairs of fixed-point-free involution of [1, 2N-2] as (z, s(z)), z < s(z);
    balanced decomposition of Delta_N = {2N-2} u {z+s(z)-(2N+1)})."""
    assert N >= 1 and N % 3 == 1
    if N == 1:
        return [], [(0,)]
    if N % 2 == 0:
        M = N // 2
        pairs = [(z, z + N - 1) for z in range(1, N)]
        dparts = [(4 * M - 2, -2 * M, -(2 * M - 2))]
        dparts += [tuple(2 * x for x in p) for p in balanced_interval(M - 2)]
    else:
        M = (N - 1) // 2
        pairs = [(1, N), (2, N + 1), (3, N - 1), (4, N + 2), (2 * N - 3, 2 * N - 2)]
        pairs += [(x, x + N - 2) for x in range(5, N - 1)]
        dparts = [(4 * M, -(2 * M + 1), -(2 * M - 1)), (4 * M - 4, -2 * M, -(2 * M - 4))]
        dparts += [tuple(2 * x for x in p) for p in balanced_interval(M - 3)]
    return pairs, dparts


def shift(parts, c):
    return [tuple(c + z for z in p) for p in parts]


def H(n):
    """Admissible partition of [n] minus W_n = {n-1, n, 3^t-2j+1}, n = 3^t + j, j = 2 mod 3, 2j+1 <= 3^t."""
    t, T = level(n)
    j = n - T
    assert t >= 1 and j % 3 == 2 and j >= 2 and 2 * j + 1 <= T
    if j == 2:
        D = {3}
        F = [(3,)]
        R = [(T,)]
    else:
        _, Pu = level(j)
        P = 3 * Pu                       # P = 3^(u+1) > j >= 3^u
        if 3 * j > T or 2 * j + 1 <= P:  # lower half of [3^u, 3^(u+1)): recurse on H(j)
            D = set(range(1, j - 1)) | {2 * j - 1}
            R = shift(balanced_interval(j - 2), T)
            F = H(j)
            if 3 * j < T:                # then F = D = ([j] \ W_j) u {p, 2j-1}
                F = F + [(P - 2 * j + 1, 2 * j - 1)]
        else:                            # upper half: involution sigma_N
            c = (P - 1) // 2
            N = j - c
            e = P - 1 - j
            pairs, dparts = sigma_delta(N)
            D = set(range(1, e + 1)) | {P + d for p in dparts for d in p}
            F = good(e) + shift(dparts, P)
            R = shift(balanced_interval(e), T)
            R += [(T + e + z, T + e + s, T - (2 * e + z + s)) for (z, s) in pairs]
    E = [(x, T - x) for x in range(1, (T + 1) // 2) if x not in D and (T - x) not in D]
    return E + F + R


def good(n):
    """Admissible partition of [n]."""
    if n == 0:
        return []
    if n == 1:
        return [(1,)]
    if n == 2:
        return [(1, 2)]
    t, T = level(n)
    if n == T:                                   # (a)
        return good(T - 1) + [(T,)]
    if 2 * n >= 3 * T + 1:                       # (b) reflection at 3T
        a = 3 * T - 1 - n
        return good(a) + [(x, 3 * T - x) for x in range(a + 1, (3 * T + 1) // 2)]
    j = n - T
    if j % 3 != 2:                               # (c) symmetric interval around T
        return good(T - j - 1) + shift(balanced_interval(j), T)
    return H(n) + [(n - 1, n, T - 2 * j + 1)]    # (d)


def verify(n, parts):
    seen = bytearray(n + 1)
    cnt = 0
    for p in parts:
        if not 1 <= len(p) <= 3 or not is_pow3(sum(p)):
            return False
        for x in p:
            if not 1 <= x <= n or seen[x]:
                return False
            seen[x] = 1
            cnt += 1
    return cnt == n


def main():
    a = sys.argv[1:]
    if a and a[0] == "--check":
        lo, hi = int(a[1]), int(a[2])
        bad = [n for n in range(lo, hi + 1) if not verify(n, good(n))]
        print(f"checked n in [{lo},{hi}]: {hi - lo + 1 - len(bad)} ok, {len(bad)} bad", bad[:20])
        sys.exit(1 if bad else 0)
    n = int(a[0]) if a else 35
    parts = sorted(tuple(sorted(p)) for p in good(n))
    print(f"n={n} valid={verify(n, parts)} parts={len(parts)}")
    print(" ".join("{" + ",".join(map(str, p)) + "}" for p in parts))


if __name__ == "__main__":
    main()
