#!/usr/bin/env python3
"""Independent checker for one-point non-amalgamation certificates.

Shares no code with ht.py / search.py.  Structures are stored as a dict
{sorted n-tuple: bit}; omega of an arbitrary injective tuple is computed via
the sign of the sorting permutation obtained from its cycle decomposition.
Embeddings are found by trying all bijections; the 'every link fails' claim
is checked by exhaustive cube covering (recursive splitting), not by SAT.

Certificate format (JSON object):
  n, k, family: list of {"t": t, "pos": [positive increasing n-tuples]}
  base_pos: positive increasing n-tuples of the base A = {0..k-1}
  a: list of bits on increasing (n-1)-tuples U of A (lex order), meaning
     omega(U + (a,)) ; same for b.
Claim: Forb(family) fails amalgamation for the one-point diagram A < A+a, A+b.
"""
import itertools as it, json, sys


def sign(tup):
    """parity of the permutation sorting tup, via cycle count"""
    s = sorted(tup)
    pos = {v: i for i, v in enumerate(s)}
    perm = [pos[v] for v in tup]
    seen = [False] * len(perm)
    cycles = 0
    for i in range(len(perm)):
        if not seen[i]:
            cycles += 1
            j = i
            while not seen[j]:
                seen[j] = True
                j = perm[j]
    return (len(perm) - cycles) % 2


class Struct:
    def __init__(self, verts, n, bits):
        self.V, self.n, self.bits = list(verts), n, bits  # bits: {sorted tuple: 0/1}

    def om(self, tup):
        return self.bits[tuple(sorted(tup))] ^ sign(tup)


def from_pos(N, n, pos):
    P = {tuple(p) for p in pos}
    return Struct(range(N), n, {T: int(T in P) for T in it.combinations(range(N), n)})


def embeds_on(F, X, S):
    """Is there a bijection F -> S (S a vertex set of X) preserving omega?"""
    n = F.n
    Ft = list(it.combinations(F.V, n))
    for img in it.permutations(S):
        phi = dict(zip(F.V, img))
        if all(F.om(T) == X.om(tuple(phi[x] for x in T)) for T in Ft):
            return True
    return False


def free_of(fam, X):
    for F in fam:
        for S in it.combinations(X.V, len(F.V)):
            if embeds_on(F, X, S):
                return False, S
    return True, None


def covered(cubes, nvars):
    """cubes: list of dict var->bit. True iff their union is all of {0,1}^nvars."""
    if any(len(c) == 0 for c in cubes):
        return True
    if not cubes:
        return False
    cnt = {}
    for c in cubes:
        for v in c:
            cnt[v] = cnt.get(v, 0) + 1
    v = max(cnt, key=cnt.get)
    for b in (0, 1):
        sub = []
        for c in cubes:
            if v in c:
                if c[v] != b:
                    continue
                c2 = dict(c)
                del c2[v]
                sub.append(c2)
            else:
                sub.append(c)
        if not covered(sub, nvars):
            return False
    return True


def check(cert):
    n, k = cert['n'], cert['k']
    fam = [from_pos(f['t'], n, f['pos']) for f in cert['family']]
    A = list(range(k))
    a, b = 'a', 'b'
    Us = list(it.combinations(A, n - 1))
    assert len(cert['a']) == len(Us) == len(cert['b'])
    Pb = {tuple(p) for p in cert['base_pos']}
    base = {T: int(T in Pb) for T in it.combinations(A, n)}
    # vertices of C: ints for A, then 'a' -> k, 'b' -> k+1 (so a<b after A in sorted order)
    ia, ib = k, k + 1

    def side(x, lst):
        bits = dict(base)
        for U, z in zip(Us, lst):
            bits[tuple(sorted(U + (x,)))] = z
        return Struct(A + [x], n, bits)

    B1, B2 = side(ia, cert['a']), side(ib, cert['b'])
    ok1, w1 = free_of(fam, B1)
    ok2, w2 = free_of(fam, B2)
    assert ok1, ('B1 contains family member', w1)
    assert ok2, ('B2 contains family member', w2)
    assert cert['a'] != cert['b'], 'identification a=b would be an amalgam'
    # link variables: (n-2)-subsets W of A, value omega(W + (a,b)) on increasing tuple
    Ws = list(it.combinations(A, n - 2))
    widx = {W: i for i, W in enumerate(Ws)}
    fixed = dict(B1.bits)
    fixed.update(B2.bits)
    cubes = []
    for F in fam:
        t = len(F.V)
        Ft = list(it.combinations(F.V, n))
        for S in it.combinations(A, t - 2):
            tgt = list(S) + [ia, ib]
            for img in it.permutations(tgt):
                phi = dict(zip(F.V, img))
                cube = {}
                good = True
                for T in Ft:
                    im = tuple(phi[x] for x in T)
                    s = tuple(sorted(im))
                    need = F.om(T) ^ sign(im)  # required bit on sorted image
                    if ia in s and ib in s:
                        W = s[:-2]
                        v = widx[W]
                        if cube.get(v, need) != need:
                            good = False
                            break
                        cube[v] = need
                    elif fixed[s] != need:
                        good = False
                        break
                if good:
                    cubes.append(cube)
    # dedupe
    cubes = [dict(c) for c in {tuple(sorted(c.items())) for c in cubes}]
    assert covered(cubes, len(Ws)), 'some link gives a family-free amalgam'
    return len(cubes)


if __name__ == '__main__':
    data = json.load(open(sys.argv[1]))
    certs = data if isinstance(data, list) else [data]
    for i, c in enumerate(certs):
        m = check(c)
        print('OK', i, c.get('name', ''), 'k=%d' % c['k'], 'cubes=%d' % m, flush=True)
    print('ALL %d CERTIFICATES VERIFIED' % len(certs))
