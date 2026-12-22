"""Exact mod-11 lifting for case-A profiles (abar_10 != 0)  --  README, Lemma A2.

All nonzero witnesses are roots of g of valuation 1/9.  Put pi := w_{m0} (m0 = min W) and
u_m := w_m / pi.  Then u_m == omega_m (mod m_L), omega_m in mu_9, and modulo 11 the whole
configuration lives in  k[pi]/(pi^9),  k = F_11(mu_9) = F_{11^6}.
Witness equations g(w_m) = 0  <=>  u_m^9 = h(pi u_m)/h(pi)   (since 11 = -pi^9/h(pi)),
determining u_m mod pi^8 uniquely (Hensel; Jacobian == diag(9 omega_m^8) mod m_L).
Necessary condition for a solution:  zeta_10 == 0 in k[pi]/(pi^9).
"""
import sys
from itertools import combinations, product
from math import comb
from data import profiles, profile_data
from levelA import survivors
from series import Ring

R = Ring(9)
BETA = {k: comb(12, k) // 11 for k in range(2, 11)}


def solve_config(S, W, omega, R=R, iters=14):
    """omega: dict m -> exponent (omega_m = xi^exponent). Returns (a, zeta, u) in R."""
    pi = R.pi(1)
    m0 = min(W)
    om = {m: R.kconst(R.xi_pow(omega[m] % 9)) for m in W}
    u = {m: om[m].copy() for m in W}
    u[m0] = R.const(1)
    for it in range(iters):
        w = {m: R.mul(pi, u[m]) for m in W}
        wp = {m: [R.const(1)] for m in W}
        for m in W:
            for e in range(1, 11):
                wp[m].append(R.mul(wp[m][-1], w[m]))
        a = [R.const(1), R.const(-1)]
        for m in range(2, 11):
            acc = R.zero()
            if m in S:
                for i in range(m):
                    acc = R.sub(acc, R.scal(comb(m, i), a[i]))
            elif m in W:
                for i in range(m):
                    acc = R.sub(acc, R.scal(comb(m, i), R.mul(a[i], wp[m][m - i])))
            a.append(acc)
        zeta = {1: R.const(-1)}
        for k in range(2, 11):
            zeta[k] = R.add(zeta[k - 1], R.scal(BETA[k], a[k]))

        def h_at(xpows):
            tot = R.zero()
            for k in range(1, 10):
                tot = R.add(tot, R.mul(zeta[k], xpows[9 - k]))
            return tot
        pipows = [R.const(1)]
        for e in range(1, 10):
            pipows.append(R.mul(pipows[-1], pi))
        hinv = R.inv(h_at(pipows))
        new = {}
        for m in W:
            if m == m0:
                new[m] = R.const(1)
            else:
                rhs = R.mul(h_at(wp[m]), hinv)
                new[m] = R.mul(om[m], R.root(rhs, 9))
        same = all((new[m] == u[m]).all() for m in W)
        u = new
        if same and it > 0:
            break
    return a, zeta, u


def check(S, Ws):
    res = {}
    for W in Ws:
        m0 = min(W)
        others = [m for m in W if m != m0]
        bad = []
        for js in product(range(9), repeat=len(others)):
            omega = {m0: 0, **dict(zip(others, js))}
            a, zeta, u = solve_config(S, W, omega)
            if R.is_zero(zeta[10]):
                bad.append(js)
        res[W] = bad
    return res


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'survivors'
    for S in profiles():
        d = profile_data(S)
        if d['abar'][10] == 0:
            continue
        if mode == 'survivors':
            Ws = survivors(S)
            if not Ws:
                continue
        else:
            T = d['T']
            if len(T) > int(mode):
                continue
            Ws = [W for n in range(1, len(T) + 1) for W in combinations(T, n)]
        res = check(S, Ws)
        alive = {W: v for W, v in res.items() if v}
        print(S, 'W tested:', len(Ws), '->', 'EXCLUDED (zeta_10 != 0 mod 11)' if not alive
              else 'zeta_10 == 0 mod pi^9 for %s' % alive, flush=True)
