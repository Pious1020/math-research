#!/usr/bin/env python3
"""Independent review checks for ../classification.md (stdlib only).

Nothing here imports the parent's count.py, verify_counts.py or construct.py.
Every construction is re-implemented from the *text* of classification.md and
opus/REPORT.md, then evaluated at concrete integers and checked as an honest
partition of [n].

Run:  python3 -I review_checks.py
"""
import json, sys, time
from functools import lru_cache
from pathlib import Path

if not __debug__:
    raise SystemExit('run without -O')
sys.setrecursionlimit(1 << 16)
HERE = Path(__file__).resolve().parent
CERT = json.loads((HERE.parent / 'counts-certificate.json').read_text())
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
        assert is_pow3(sum(b)), b
        for x in b:
            assert 1 <= x <= n and x not in seen, (n, x, b)
            seen.add(x)
    assert len(seen) == n, (n, len(seen))


def canon(parts):
    return frozenset(frozenset(b) for b in parts)


def three_distinct(sols, n):
    for p in sols:
        check_partition(p, n)
    assert len(sols) == 3 and len({canon(p) for p in sols}) == 3


# ---------------------------------------------------------------- A. small counts
def count_smallest_first(n):
    """Exact count, smallest uncovered element first (different branching from parent)."""
    pw = [3 ** k for k in range(20) if 3 ** k <= 3 * n]

    @lru_cache(None)
    def f(mask):
        if mask == 0:
            return 1
        x = (mask & -mask).bit_length()
        rest = mask & ~(1 << (x - 1))
        tot = f(rest) if is_pow3(x) else 0
        for p in pw:
            y = p - x
            if x < y <= n and rest >> (y - 1) & 1:
                tot += f(rest & ~(1 << (y - 1)))
            for y in range(x + 1, n + 1):
                z = p - x - y
                if z <= y:
                    break
                if z <= n and rest >> (y - 1) & 1 and rest >> (z - 1) & 1:
                    tot += f(rest & ~(1 << (y - 1)) & ~(1 << (z - 1)))
        return tot
    return f((1 << n) - 1)


small = [count_smallest_first(n) if n else 1 for n in range(31)]
claimed = [1, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 2, 1, 20, 17, 56, 95, 33, 11, 2, 7, 1, 2, 1, 1]
assert small[:27] == claimed == CERT['small_counts'], small
assert small[27:31] == [1, 1, 1, 1]
print('A  exact counts n<=30 (smallest-first DP):', small, f'{time.time()-T0:.1f}s')


def predicted(n):
    """The classification as stated: 1, 2, or 3 meaning >=3."""
    if n in (1, 2, 3, 4):
        return 1
    if n == 13:
        return 2
    t, T = 0, 1
    while T < n + 8:
        t, T = t + 1, 3 * T
    for tt in range(2, t + 2):
        j = n - 3 ** tt
        if j in (-4, -2, -1, 0, 1, 2, 3, 5):
            return 1
        if j == -3 or (j == -6 and tt >= 3):
            return 2
    return 3


assert [min(3, c) for c in small[1:]] == [predicted(n) for n in range(1, 31)]
OPUS_SMALL = {int(a): int(b) for a, b in (l.split() for l in
              (HERE.parent / 'opus/count_small.txt').read_text().splitlines()
              if l and not l.startswith('exit'))}
assert all(min(3, OPUS_SMALL[n]) == predicted(n) for n in OPUS_SMALL)
print('A  classification formula agrees with exhaustive counts n<=43')


# ---------------------------------------------------------------- B. templates at concrete powers
TABLE = {  # copied from the table in classification.md, not from code
    'low': dict(zip([4, 6, 7], [5, 6, 7])),
    'short': dict(zip([4, 6, 7, 8, 9, 10, 11, 12, 13, 14], [6, 7, 9, 9, 10, 12, 12, 16, 14, 16])),
    'near': dict(zip([-6, -4, -3, -2, -1, 0, 1, 2, 3, 5], [7, 5, 3, 3, 2, 3, 3, 4, 6, 7])),
}
checked = 0
for kind, rows in TABLE.items():
    assert set(map(int, CERT['templates'][kind])) == set(rows)
    for j, c in rows.items():
        certs = CERT['templates'][kind][str(j)]
        if kind == 'low':
            RP = [(T, 3 * T) for T in (27, 81, 243, 729, 3 ** 9)]
        elif kind == 'short':
            RP = [(0, P) for P in (81, 243, 729, 3 ** 9)]
        else:
            RP = [(R, P) for R in (27, 81, 243, 729) for P in (81, 243, 729, 2187, 3 ** 10) if P >= 3 * R]
        for R, P in RP:
            if kind == 'low':
                n = R + j
                extra = [(x, R - x) for x in range(c + 1, (R + 1) // 2)]
            elif kind == 'short':
                n = P - 1 - j
                extra = [(x, P - x) for x in range(c + 1, (P + 1) // 2)]
            else:
                n = P - 1 - (R + j)
                extra = [(x, R - x) for x in range(c + 1, (R + 1) // 2)]
                extra += [(x, P - x) for x in range(R + c + 1, (P + 1) // 2)]
            sols = [[tuple(u + v * R + w * P for u, v, w in B) for B in cert] + extra for cert in certs]
            three_distinct(sols, n)
            checked += 1
print(f'B  23 templates evaluated at {checked} concrete (R,P) choices: valid, 3 distinct each')


# ---------------------------------------------------------------- C. three balanced partitions (Sec. 3)
def L1(ell):
    k, r = divmod(ell, 3)
    A = [(-3 * k + i, 1 + i, 3 * k - 1 - 2 * i) for i in range(k)]
    B = [(-2 * k + i, -k + i, 3 * k - 2 * i) for i in range(k)]
    return A, B, ([(0,)] if r == 0 else [(-ell, 0, ell)])


def third(ell):
    k = ell // 3
    A, B, X = L1(ell)
    r = k // 3
    if k % 3 == 0:
        old, new = [B[0], B[r], B[2 * r]], [(-6 * r, -r, 7 * r), (-5 * r, -4 * r, 9 * r), (-3 * r, -2 * r, 5 * r)]
    elif k % 3 == 1:
        old = [A[0], B[r + 1], A[2 * r + 1]]
        new = [(-9 * r - 3, 2 * r + 2, 7 * r + 1), (-7 * r - 2, -2 * r, 9 * r + 2), (-5 * r - 1, 1, 5 * r)]
    elif k == 5:
        old, new = [A[0], B[2], A[3], B[4]], [(-15, 7, 8), (-12, 1, 11), (-8, -6, 14), (-3, -1, 4)]
    else:
        assert r >= 2
        old = [A[r], B[2 * r + 2], B[3 * r + 1]]
        new = [(-8 * r - 6, 3 * r + 4, 5 * r + 2), (-4 * r - 2, -3 * r - 3, 7 * r + 5), (-r, -1, r + 1)]
    base = A + B + X
    assert len(set(old)) == len(old) and all(b in base for b in old)
    assert sorted(sum(old, ())) == sorted(sum(new, ()))
    assert all(len(set(b)) == 3 and sum(b) == 0 for b in new)
    return [b for b in base if b not in old] + new


def three_balanced(ell):
    A, B, X = L1(ell)
    P1 = A + B + X
    return [P1, [tuple(-x for x in b) for b in P1], third(ell)]


def check_balanced(parts, ell):
    flat = sorted(x for b in parts for x in b)
    assert flat == list(range(-ell, ell + 1))
    assert all((len(b) == 3 and sum(b) == 0) or b == (0,) for b in parts)


for ell in range(9, 1500):
    if ell % 3 == 2:
        continue
    ps = three_balanced(ell)
    for p in ps:
        check_balanced(p, ell)
    assert len({canon(p) for p in ps}) == 3, ell
print('C  Sec.3: 3 distinct balanced partitions of [-l,l] for all 9<=l<1500, l%3!=2 (replacements matched by triple, not index)')


# ---------------------------------------------------------------- D. H(n) upper half, assembled at concrete T
def sigma_L5(N):
    """B-B involution sigma_N from the formulas in opus/REPORT.md (L5), with the L1 decomposition of Delta."""
    if N % 2 == 0:
        M = N // 2
        pairs = [(z, z + N - 1) for z in range(1, N)]
        head = [(4 * M - 2, -2 * M, -(2 * M - 2))]
        rad = M - 2
    else:
        M = (N - 1) // 2
        pairs = [(1, N), (2, N + 1), (3, N - 1), (4, N + 2), (2 * N - 3, 2 * N - 2)] + \
                [(x, x + N - 2) for x in range(5, N - 1)]
        head = [(4 * M, -(2 * M + 1), -(2 * M - 1)), (4 * M - 4, -2 * M, -(2 * M - 4))]
        rad = M - 3
    return pairs, head, rad


@lru_cache(None)
def good_small(e):
    """Some good partition of [e] (first solution of a largest-first DFS with failure memo)."""
    dead = set()

    def dfs(mask):
        if mask == 0:
            return []
        if mask in dead:
            return None
        x = mask.bit_length()
        rest = mask & ~(1 << (x - 1))
        cands = [()] if is_pow3(x) else []
        for p in (3 ** k for k in range(1, 12)):
            if p <= x or p - x > 2 * x - 3:
                continue
            y = p - x
            if y < x:
                cands.append((y,))
            cands += [(y, p - x - y) for y in range(min(x - 1, p - x - 1), 0, -1) if p - x - y < y]
        for c in cands:
            if all(rest >> (y - 1) & 1 for y in c):
                sub = dfs(rest & ~sum(1 << (y - 1) for y in c))
                if sub is not None:
                    return sub + [(x,) + c]
        dead.add(mask)
        return None
    sol = dfs((1 << e) - 1)
    check_partition(sol, e) if e else None
    return sol


def check_sigma(N, Q, pairs, blocks):
    K = 2 * N - 2
    assert sorted(x for p in pairs for x in p) == list(range(1, K + 1))
    Delta = {2 * N - 2} | {z + s - 2 * N - 1 for z, s in pairs}
    assert len(Delta) == N  # gives (i): distinct pair sums, and 4N-3 not a pair sum
    assert all(abs(d) <= K for d in Delta)
    assert not any(Q - d in Delta for d in Delta)  # T=3Q non-collision
    assert sorted(x for b in blocks for x in b) == sorted(Delta)
    assert all((len(b) == 3 and sum(b) == 0) or tuple(b) == (0,) for b in blocks)


def assemble(T, Q, N, pairs, dblocks, central):
    j = (Q - 1) // 2 + N
    e = Q - 1 - j
    n = T + j
    assert j % 3 == 2 and 2 * j + 1 > Q and 2 * j + 1 <= T and T >= 3 * Q
    F = good_small(e) + [tuple(Q + d for d in b) for b in dblocks]
    D = {x for b in F for x in b}
    Rp = [tuple(T + x for x in b) for b in central]
    Rp += [(T + e + z, T + e + s, T - 2 * e - z - s) for z, s in pairs]
    E = [(x, T - x) for x in range(1, (T + 1) // 2) if x not in D and T - x not in D]
    parts = [(T + j - 1, T + j, T - 2 * j + 1)] + F + Rp + E
    check_partition(parts, n)
    return n, parts


cnt = 0
for N, Q in [(4, 9), (7, 27), (10, 27), (13, 27)]:
    sols = CERT['involutions'][str(N)]
    assert len(sols) == 3 and len({frozenset(map(tuple, s[0])) for s in sols}) == 3
    e = Q - 1 - ((Q - 1) // 2 + N)
    for T in (3 * Q, 9 * Q, 27 * Q, 81 * Q):
        outs = []
        for pairs, blocks in sols:
            pairs = [tuple(p) for p in pairs]
            check_sigma(N, Q, pairs, blocks)
            A, B, X = L1(e)
            n, parts = assemble(T, Q, N, pairs, [tuple(b) for b in blocks], A + B + X)
            outs.append(parts)
        three_distinct(outs, n)
        cnt += 1
# the generic case Q>=81, e in {0,3,6}: repartition the dilated interval of Delta_N
for Q in (81, 243):
    for e in (0, 3, 6):
        N = (Q - 1) // 2 - e
        pairs, head, rad = sigma_L5(N)
        assert N >= 34 and rad % 3 == 0 and rad >= 9
        for T in (3 * Q, 9 * Q):
            outs = []
            for bp in three_balanced(rad):
                blocks = head + [tuple(2 * x for x in b) for b in bp]
                check_sigma(N, Q, pairs, blocks)
                A, B, X = L1(e)
                n, parts = assemble(T, Q, N, pairs, blocks, A + B + X)
                outs.append(parts)
            three_distinct(outs, n)
            cnt += 1
# the generic case e>=9: repartition [-e,e]
for Q in (27, 81):
    for j in range((Q + 1) // 2, Q):
        if j % 3 != 2:
            continue
        e, N = Q - 1 - j, j - (Q - 1) // 2
        if e < 9:
            continue
        if N == 1:
            pairs, blocks = [], [(0,)]
        else:
            pairs, head, rad = sigma_L5(N)
            blocks = head + [tuple(2 * x for x in b) for b in sum(L1(rad), [])]
        T = 3 * Q
        outs = [assemble(T, Q, N, pairs, blocks, cp)[1] for cp in three_balanced(e)]
        three_distinct(outs, T + j)
        cnt += 1
print(f'D  H-upper assemblies (4 certificates, Q>=81 dilations, e>=9): {cnt} concrete (T,j) checks pass')

# arithmetic claims of Sec.5 for every Q up to 3^14
for u in range(2, 15):
    Q = 3 ** u
    for j in range((Q + 1) // 2, Q):
        if j % 3 != 2 or j < 8:   # j<8 is settled by Sec.2 / low
            continue
        e, N = Q - 1 - j, j - (Q - 1) // 2
        assert e % 3 == 0 and N % 3 == 1 and j == e + 2 * N
        if e < 9:
            rad = N // 2 - 2 if N % 2 == 0 else (N - 1) // 2 - 3
            assert (Q, N) in [(9, 4), (27, 7), (27, 10), (27, 13)] or (N >= 34 and rad % 3 == 0 and rad >= 9)
print('D  Sec.5 arithmetic (e%3, N%3, N>=34, radius%3==0 and >=9) for Q<=3^14')


# ---------------------------------------------------------------- E. coverage audit of the induction in Sec.5
def bucket(n):
    t, T = 0, 1
    while 3 * T <= n:
        t, T = t + 1, 3 * T
    P = 3 * T
    assert T >= 27
    if 2 * n > P:
        a = P - 1 - n
        assert 0 <= a < (P - 1) // 2
        if a in (0, 1, 2, 3, 5):
            return 'S1'
        if a <= 14:
            return 'short'
        if predicted(a) == 3:
            return 'reflect'
        for R in (3 ** k for k in range(3, t + 2)):
            if a - R in TABLE['near']:
                assert 27 <= R <= T and P >= 3 * R
                return 'near'
        raise AssertionError(('upper gap', n))
    j = n - T
    assert 2 * j + 1 <= T
    if j in (0, 1, 2, 3, 5):
        return 'S2'
    if j in (4, 6, 7):
        return 'low'
    if j % 3 != 2:
        assert j >= 9
        return 'S3'
    assert j >= 8
    Q = 3
    while Q <= j:
        Q *= 3
    if 2 * j + 1 <= Q:
        assert j - 2 >= 9
        return 'hard-lower'
    assert T >= 3 * Q
    e, N = Q - 1 - j, j - (Q - 1) // 2
    if e >= 9:
        return 'hard-e'
    if Q >= 81:
        return 'hard-dil'
    assert (Q, N) in [(9, 4), (27, 7), (27, 10), (27, 13)]
    return 'hard-cert'


from collections import Counter
NMAX = 3 ** 12
hist = Counter(bucket(n) for n in range(27, NMAX))
print(f'E  every 27<=n<{NMAX} lands in a covered case:', dict(hist), f'{time.time()-T0:.1f}s')


# ---------------------------------------------------------------- F. exact families via reduced instances
def count_reduced(targets, m):
    """# partitions of small [1,m] into small-only blocks (<=3 elts, sum 3^k) and complements
    X (|X| in {1,2}, sum X = s) of the targets s, each target exactly once."""
    targets = tuple(sorted(targets))
    pw = [3 ** k for k in range(12)]

    @lru_cache(None)
    def g(smask, tmask):
        if smask == 0:
            return 1 if tmask == 0 else 0
        x = smask.bit_length()                    # largest remaining small element
        rest = smask & ~(1 << (x - 1))
        rem_t = [s for i, s in enumerate(targets) if tmask >> i & 1]
        budget = sum(i + 1 for i in range(x) if smask >> i & 1) - sum(rem_t)
        if budget < 0 or (rem_t and max(rem_t) > 2 * x - 1):
            return 0
        tot = 0
        # x as largest element of a small-only block (its sum p is at most the mass budget)
        for p in pw:
            if p < x or p > budget:
                continue
            if p == x:
                tot += g(rest, tmask)
                continue
            y = p - x
            if y < x and rest >> (y - 1) & 1:
                tot += g(rest & ~(1 << (y - 1)), tmask)
            for y in range(min(x - 1, p - x - 1), 0, -1):
                z = p - x - y
                if z >= y:
                    break
                if rest >> (y - 1) & 1 and rest >> (z - 1) & 1:
                    tot += g(rest & ~(1 << (y - 1)) & ~(1 << (z - 1)), tmask)
        # x as largest element of a target complement
        for i, s in enumerate(targets):
            if not tmask >> i & 1 or s < x:
                continue
            tm = tmask & ~(1 << i)
            if s == x:
                tot += g(rest, tm)
            elif s - x < x and rest >> (s - x - 1) & 1:
                tot += g(rest & ~(1 << (s - x - 1)), tm)
        return tot
    return g((1 << m) - 1, (1 << len(targets)) - 1)


def g_upper(a):
    m = a * (a + 1) // 2
    return count_reduced(range(a + 1, m + 1), m)


def deviation_covers(j, m):
    """All ways to put deviations +1..+j into zero-sum triples over {+1..+j} u {0} u {-1..-m}.
    Yields (S, used_zero)."""
    def rec(pos, used_neg, zero):
        if not pos:
            yield frozenset(used_neg), zero
            return
        i = max(pos)
        rest = pos - {i}
        for i2 in sorted(rest):  # (i, i2, -(i+i2))
            s = i + i2
            if s <= m and s not in used_neg:
                yield from rec(rest - {i2}, used_neg | {s}, zero)
        for b in range(0, i):    # (i, -b, -c), 0<=b<c, b+c=i
            c = i - b
            if b >= c:
                break
            if c in used_neg or (b in used_neg) or (b == 0 and zero):
                continue
            yield from rec(rest, used_neg | {c} | ({b} if b else set()), zero or b == 0)
    yield from rec(frozenset(range(1, j + 1)), frozenset(), False)


def g_lower(j):
    m = j * (j + 1) // 2
    tot = 0
    for S, zero in deviation_covers(j, m):
        if sum(S) == m:
            tot += count_reduced([s for s in range(1, m + 1) if s not in S], m)
    return tot


# consistency with exhaustive counts where the stable range already starts at 27
for a in range(0, 5):
    assert g_upper(a) == OPUS_SMALL[26 - a], a
for j in range(0, 5):
    assert g_lower(j) == OPUS_SMALL[27 + j], j
up = {a: g_upper(a) for a in range(0, 15)}
lo = {j: g_lower(j) for j in range(0, 9)}
print('F  stable upper counts g(a)=f(3^t-1-a), 3^t>=max(27,a(a+1)+1):', up)
print('F  stable lower counts g\'(j)=f(3^t+j), 3^t>=max(27,j(j+1)+1):', lo)
assert [a for a in up if up[a] <= 2] == [0, 1, 2, 3, 5] and up[2] == up[5] == 2
assert [j for j in lo if lo[j] <= 2] == [0, 1, 2, 3, 5] and all(lo[j] == 1 for j in (0, 1, 2, 3, 5))
print(f'ALL REVIEW CHECKS PASS ({time.time()-T0:.1f}s)')
