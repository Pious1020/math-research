"""Level-1 (leading-order) test for case-A profiles (abar_10 != 0): all roots of g have valuation 1/9.

Lemma A (README, Section 3): if W = {m in T : witness w_m != 0} is nonempty, d = min_{m in W} d_m,
M = {m in W : d_m = d}, then  sum_{m in M} c_m * omega_m^d = 0  in F_11(mu_9) for some omega in mu_9^M,
where c_m = lambar_m * C(m, i_m) * abar_{i_m} (mod 11).
"""
from itertools import combinations, product
from data import profiles, profile_data, P

# F_{11^6} = F_11[x]/(x^6 + x^3 + 1); xi = x is a primitive 9th root of unity.
MOD = [1, 0, 0, 1, 0, 0, 1]  # x^6 + x^3 + 1, low degree first


def mul(a, b):
    r = [0] * 11
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = (r[i + j] + x * y) % P
    for k in range(10, 5, -1):  # reduce x^k = -(x^(k-3) + x^(k-6))
        c = r[k]
        if c:
            r[k] = 0
            r[k - 3] = (r[k - 3] - c) % P
            r[k - 6] = (r[k - 6] - c) % P
    return r[:6]


def power(a, n):
    r = [1, 0, 0, 0, 0, 0]
    for _ in range(n):
        r = mul(r, a)
    return r


XI = [0, 1, 0, 0, 0, 0]
MU9 = [power(XI, j) for j in range(9)]
assert power(XI, 9) == [1, 0, 0, 0, 0, 0] and power(XI, 3) != [1, 0, 0, 0, 0, 0]


def irreducible_check():
    # x^6+x^3+1 irreducible over F_11 <=> no root/factor; equivalently ord of 11 mod 9 is 6:
    assert [pow(11, k, 9) for k in range(1, 7)].index(1) == 5


def solvable(cs, d):
    """Is sum c_j * eta_j = 0 solvable with eta_j in {omega^d : omega in mu_9}?"""
    etas = {tuple(power(XI, (d * j) % 9)) for j in range(9)}
    etas = [list(e) for e in etas]
    cs = [c % P for c in cs if c % P]
    if not cs:
        return True
    for choice in product(range(len(etas)), repeat=len(cs)):
        s = [0] * 6
        for c, k in zip(cs, choice):
            s = [(u + c * w) % P for u, w in zip(s, etas[k])]
        if not any(s):
            return True
    return False


def survivors(S):
    r = profile_data(S)
    T, info = r['T'], r['info']
    out = []
    for n in range(1, len(T) + 1):
        for W in combinations(T, n):
            d = min(info[m]['d'] for m in W)
            M = [m for m in W if info[m]['d'] == d]
            if solvable([info[m]['c'] for m in M], d):
                out.append(W)
    return out


if __name__ == '__main__':
    irreducible_check()
    dead, alive = [], []
    for S in profiles():
        r = profile_data(S)
        if r['abar'][10] == 0:
            continue
        sv = survivors(S)
        (alive if sv else dead).append(S)
        print(S, 'EXCLUDED' if not sv else 'survivors=%d e.g. %s' % (len(sv), sv[:6]))
    print('case A excluded:', len(dead), 'remaining:', len(alive))
