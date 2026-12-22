"""Independent exhaustive cube searches for Theorem 2, Section 4, Section 5 and
the general-E extension.  Multisets of generators are searched in
nondecreasing order with a bitset of reachable sums (empty sum included);
dead (left, lo, reach) states are memoised."""
import sys
from math import gcd
from itertools import combinations
if not __debug__:
    raise SystemExit('run without -O')


def search(N, allowed, d, find_all=False):
    full = (1 << N) - 1
    forb = full ^ allowed
    dead = set()
    found = []

    def rot(S, x):
        return ((S << x) & full) | (S >> (N - x)) if x else S

    def ext(left, reach, lo, pre):
        if left == 0:
            found.append(pre)
            return True
        key = (left, lo, reach)
        if key in dead:
            return False
        ok = False
        for x in range(lo, N):
            if not allowed >> x & 1:
                continue
            sh = rot(reach, x)
            if sh & forb:
                continue
            if ext(left - 1, reach | sh, x, pre + (x,)):
                ok = True
                if not find_all:
                    return True
        if not ok:
            dead.add(key)
        return ok
    ext(d, 1, 0, ())
    return found


def mask(S):
    return sum(1 << s for s in S)


def maxdim(N, allowed, cap):
    d = 0
    while d < cap and search(N, allowed, d + 1):
        d += 1
    return d


def A_E(m, l, E):
    N = m * l
    return N, mask([x for x in range(N) if x % m or (x // m) in E])


def thm2(maxN):
    cnt = 0
    for m in range(2, 9):
        for l in range(2, maxN // m + 1):
            for e in range(1, l):
                N, al = A_E(m, l, {e})
                pred = 2 * m - 1 if gcd(gcd(m, l), e) == 1 else m
                assert search(N, al, pred), (m, l, e)
                assert not search(N, al, pred + 1), (m, l, e)
                # witness structure for every length in (m, pred]
                for d in range(m + 1, pred + 1):
                    for w in search(N, al, d, find_all=True):
                        ok = False
                        for b in range(N):
                            if gcd(b, m) != 1 or (b - e) % l:
                                continue
                            cs = []
                            for x in w:
                                c = next((c for c in range(1, 2 * m) if c * b % N == x), None)
                                if c is None:
                                    break
                                cs.append(c)
                            else:
                                if sum(cs) < 2 * m:
                                    ok = True
                                    break
                        assert ok, ('witness', m, l, e, w)
                cnt += 1
    print('PASS Theorem 2 exact height + witness form, cases', cnt, 'N <=', maxN, flush=True)


def sec4():
    N, al = 36, mask(set(range(36)) - {0, 6, 24, 30})
    w7 = search(N, al, 7)
    assert w7 and not search(N, al, 8)
    print('PASS Sec4: C36 minus {0,6,24,30}: 7-cube e.g.', w7[0], '; no 8-cube', flush=True)


def sec5():
    for d in range(5, 400):
        if d in (6, 8):
            continue
        m = d - 1 if d % 2 else d - 2
        assert m % 2 == 0 and m < d and 3 * d < 4 * m, d
    for m in (4, 6, 8, 10):
        N, al = A_E(m, 4, {2})
        assert search(N, al, m) and not search(N, al, m + 1)
        print(f'PASS Sec5: C_{N} minus {{0,{m},{3*m}}}: height {m}, density {N-3}/{N}', flush=True)


if __name__ == '__main__':
    which = sys.argv[1]
    if which == 'thm2':
        thm2(int(sys.argv[2]))
    elif which == 'sec4':
        sec4()
    elif which == 'sec5':
        sec5()
