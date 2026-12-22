"""Exact log terms for any fixed derivative. Uses a finite sequence of polynomial operations."""
import sympy as sp
from math import comb

x, h = sp.symbols("mu h")
r = x*x-sp.Rational(1,4)


def even_average(poly):
    return sum(p*sp.Rational(comb(j,j//2),4**j) for (j,),p in
               sp.Poly(poly,x).terms() if j%2 == 0)


def logs(d, degree):
    # E[(j+1/2)^k] under the geometric law with ratio exp(-t).
    moments = [sp.Integer(1)]
    for _ in range(2*d):
        f = moments[-1]
        moments.append(sp.expand(x*f+r*sp.diff(f,x)))
    # W = Z_reverse,infinity / (N^(2d) g)
    y = sp.Symbol("y")
    w = sp.Poly(sp.prod((1-h*(y+sp.Rational(2*i+1-d,2)))**2 for i in range(d)),h,y)
    W = [sp.Integer(0)]*(degree+1)
    for (j,k),c in w.terms():
        if j <= degree:
            W[j] += c*moments[k]
    # h W' = W h (log W)' and squaring the normalized density.
    L, F = [sp.Integer(0)], [sp.Integer(1)]
    for j in range(1,degree+1):
        z = sp.expand(W[j]-sum(k*L[k]*W[j-k] for k in range(1,j))/j)
        L.append(z)
        f = sp.expand((2*x*sp.diff(z,x)+r*sp.diff(z,x,2) -
                       sum(F[k]*F[j-k] for k in range(1,j)))/2)
        assert sp.expand(f.subs(x,-x)-(-1)**j*f) == 0
        F.append(f)
    return [even_average(f) for f in F]


if __name__ == "__main__":
    for d in range(7):
        a = logs(d,10)
        assert a[2] == -sp.Rational(d,4)
        assert all(v == 0 for v in a[1::2])
        print(f"d={d}   log coefficients in pi*E (orders 2..10, even):",*a[2::2])
