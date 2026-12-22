"""Extension: A_E = (C_N \\ mC_N) u mE for every E in C_l \\ {0} (0 in E gives
unbounded cubes).  Exact height h(E) versus the bounds
   upper U = (t(E)+1)m - 1,   t(E) = projective-cube height of E inside C_l,
   lower L = (j+1)m - 1 where j = max length of {b,2b,..,jb} in E with b
             compatible (gcd(b,m,l)=1 possible), and L >= m when E nonempty.
Also: d=6 search inside this family (complement contained in a subgroup)."""
import sys
from math import gcd
from itertools import combinations
from cubes import search, mask, maxdim, A_E


def t_of(l, E):
    al = mask(E)
    return maxdim(l, al, 64)


def lower(m, l, E):
    if not E:
        return m - 1
    best = m
    for b in range(l):
        if gcd(gcd(m, l), b) != 1:
            continue
        j = 0
        while j + 1 < l and ((j + 1) * b) % l in E:
            j += 1
        best = max(best, (j + 1) * m - 1)
    return best


def run(maxN):
    seen = 0
    gaps = []
    for m in range(2, 7):
        for l in range(2, maxN // m + 1):
            N = m * l
            for r in range(1, l):
                for E in combinations(range(1, l), r):
                    E = set(E)
                    t = t_of(l, E)
                    U = (t + 1) * m - 1
                    L = lower(m, l, E)
                    _, al = A_E(m, l, E)
                    h = maxdim(N, al, U + 1)
                    assert L <= h <= U, (m, l, E, L, h, U)
                    seen += 1
                    if h != L:
                        gaps.append((m, l, sorted(E), L, h, U))
    print('PASS bounds L<=h<=U for', seen, 'sets E, N <=', maxN)
    print('cases with h > L (lower bound not tight):', len(gaps))
    for g in gaps:
        print('  m=%d l=%d E=%s  L=%d h=%d U=%d' % g)


def d6(maxN):
    """Search A with complement Z inside a subgroup mC_N, 0 in Z, |A| > 5N/6,
    and no projective 6-cube.  Only m<=5 can work (m>=7: six 1's; m=6: needs
    Z = whole subgroup).  Z is taken up to multiplication by units of C_l
    (every unit of C_l lifts to a unit of C_N, which fixes mC_N)."""
    tested = 0
    for N in range(6, maxN + 1):
        for m in range(2, 6):
            if N % m:
                continue
            l = N // m
            units = [u for u in range(1, l) if gcd(u, l) == 1]
            maxz = (N - 1) // 6
            n0 = tested
            for s in range(0, maxz):
                for Zr in combinations(range(1, l), s):
                    if any(tuple(sorted(u * z % l for z in Zr)) < Zr for u in units):
                        continue
                    Z = {0} | {m * z for z in Zr}
                    al = mask(set(range(N)) - Z)
                    tested += 1
                    if not search(N, al, 6):
                        print('COUNTEREXAMPLE d=6', N, m, sorted(Z), flush=True)
            print(f'  N={N} m={m}: {tested-n0} classes of Z, max |Z|={maxz}', flush=True)
    print('d=6 family search done: tested', tested, 'classes, N <=', maxN, flush=True)


if __name__ == '__main__':
    if sys.argv[1] == 'E':
        run(int(sys.argv[2]))
    elif sys.argv[1] == 'd6':
        d6(int(sys.argv[2]))


def pairs(spec):
    """Exact heights for every E in C_l \\ {0}, selected (m,l); print table of
    heights against t(E) and the compatible-progression lower bound L."""
    for m, l in spec:
        N = m * l
        rows = {}
        for r in range(1, l):
            for E in combinations(range(1, l), r):
                E = set(E)
                t = t_of(l, E)
                U = (t + 1) * m - 1
                L = lower(m, l, E)
                L2 = max(L, m - 1 + t)
                _, al = A_E(m, l, E)
                h = maxdim(N, al, U + 1)
                assert L2 <= h <= U, (m, l, E, L2, h, U)
                rows.setdefault((L2, h, U), []).append(sorted(E))
        print(f'm={m} l={l}: (L2,h,U) -> #E, example', flush=True)
        for key in sorted(rows):
            print('   ', key, len(rows[key]), rows[key][0], flush=True)


if __name__ == '__main__' and sys.argv[1] == 'pairs':
    pairs([(6, 6), (4, 6), (6, 4), (5, 5), (4, 8), (3, 9), (6, 8), (8, 4)])
