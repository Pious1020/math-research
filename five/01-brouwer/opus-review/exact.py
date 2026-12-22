"""Exact (sympy) checks: bull family spectrum, Z-iteration fixed point, delta>0 asymptotics."""
import sympy as sp
x = sp.Symbol('x'); d, t = sp.symbols('d t', positive=True)
def lap(B):
    r, s = B.shape; n = r + s; L = sp.zeros(n, n)
    for i in range(r):
        for j in range(r):
            L[i, j] = (r - 1 + sum(B[i, :])) if i == j else -1
        for j in range(s):
            L[i, r + j] = L[r + j, i] = -B[i, j]
    for j in range(s): L[r + j, r + j] = sum(B[:, j])
    return L
for n in range(4, 21):
    s = n - 2; B = sp.ones(2, s); B[0, s - 2] = 0; B[1, s - 1] = 0
    cp = sp.factor(lap(B).charpoly(x).as_expr())
    want = x * (x - 2) ** (n - 5) * (x**2 - n*x + n - 2) * (x**2 - n*x + n) if n >= 5 else x*(x-2)*(x**2-4*x+2)
    ok = sp.expand(cp - want) == 0
    # gap_2 = top two roots - m - 3, m = 2n-5 ; top two roots are (n+sqrt(d^2+4))/2, (n+sqrt(d^2-4))/2, d=n-2
    dd = n - 2; top = (n + sp.sqrt(dd**2 + 4)) / 2 + (n + sp.sqrt(dd**2 - 4)) / 2
    gap = sp.simplify(top - (2*n - 5) - 3 + dd - (sp.sqrt(dd**2+4) + sp.sqrt(dd**2-4))/2)
    print(n, 'charpoly ok' if ok else ('MISMATCH', cp), 'gap2+delta =', gap)
# minimal fixed point of Z = t(P + Z^2)/d, P = swap: eigen-coordinates u (P=+1), v (P=-1)
u = (d - sp.sqrt(d**2 - 4*t**2)) / (2*t); v = (d - sp.sqrt(d**2 + 4*t**2)) / (2*t)
print('u eq:', sp.simplify(t*(1 + u**2) - d*u), ' v eq:', sp.simplify(t*(v**2 - 1) - d*v))
print('tr Z* at t=1:', sp.simplify((u + v).subs(t, 1)))
print('delta(d) series at d=oo:', sp.series(d - (sp.sqrt(d**2+4) + sp.sqrt(d**2-4))/2, d, sp.oo, 8))
# beta = (u - v)/2 >= 0 and alpha = (u+v)/2 >= 0 for d >= 2, 0<t<=1 (iterates are entrywise >= 0)
for dv in [2, 3, 9, 50]:
    for tv in [sp.Rational(1, 2), sp.Rational(99, 100), 1]:
        al = ((u + v) / 2).subs({d: dv, t: tv}); be = ((u - v) / 2).subs({d: dv, t: tv})
        assert al >= 0 and be >= 0, (dv, tv)
print('alpha,beta >= 0 spot checks ok')
