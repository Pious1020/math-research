"""Exact brute-force check of the explicit diagonal measures (Theorem A).
P = 2^a 3^b, a in {1,2}.  mu(x) = c * alpha(i, k) with c = 6/P, i = v_2(x mod 2^a) (i = a if x = 0 mod 2^a),
k = v_3(x mod 3^b) (k = b if x = 0 mod 3^b).  Checks nu(y) = sum_{j=1..5} mu({x : j x = y}) <= 6/P for all y
and total mass >= 1, by enumerating all x in Z_P.  (Lifting to N = P*M, gcd(M,30)=1, is exact: see REPORT.)"""
import sys
from fractions import Fraction as F
def v(x, p, e):
    if x == 0: return e
    k = 0
    while x % p == 0: x //= p; k += 1
    return k
def alpha(a, i, k, b):
    par = 'H' if k == 0 else ('T' if k >= b-1 else ('O' if k % 2 else 'E'))
    if a == 2:
        tab = {(0, 'H'): F(1, 3), (0, 'E'): F(1, 4), (1, 'H'): F(1, 6), (1, 'O'): F(1, 6), (2, 'O'): F(1, 6)}
    else:
        tab = {(0, 'H'): F(1, 3), (0, 'E'): F(1, 4), (1, 'H'): F(1, 12), (1, 'O'): F(1, 6)}
    return tab.get((i, par), F(0))
def check(a, b):
    A2, B3 = 2**a, 3**b; P = A2*B3; c = F(6, P)
    mu = [c * alpha(a, v(x % A2, 2, a), v(x % B3, 3, b), b) for x in range(P)]
    nu = [F(0)] * P
    for x in range(P):
        if mu[x]:
            for j in range(1, 6): nu[(j*x) % P] += mu[x]
    return sum(mu), max(nu) / c
if __name__ == '__main__':
    for a in (1, 2):
        for b in range(4, int(sys.argv[1]) + 1):
            mass, mx = check(a, b)
            print(f'a={a} b={b} P={2**a*3**b} mass={mass} ({float(mass):.5f} >= 1: {mass >= 1})  max nu/(6/P)={mx} (<=1: {mx <= 1})', flush=True)
