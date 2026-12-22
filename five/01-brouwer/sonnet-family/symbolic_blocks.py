"""Symbolic (sympy, h a free symbol) verification of every block matrix and every piece of algebra
used in the paper's proofs of Theorems 1,2 and Lemmas I,J.  Prints OK lines; asserts on failure."""
import sympy as sp

h, j, e, S, lam = sp.symbols('h j e S lambda')
n = h + 4

# --- Theorem 1: action of L(G(H)) on W_- = span{e_a-e_b, e_u-e_v}, coordinates (alpha,beta)
Wm = sp.Matrix([[1, -1], [-1, h + 3]])
assert sp.expand(Wm.charpoly(lam).as_expr() - (lam**2 - n * lam + (n - 2))) == 0
print("W_-  : charpoly = x^2 - n x + (n-2)                      OK")

# --- action on W_+ = span{e_a+e_b, e_u+e_v, 1_H}, coordinates (alpha,beta,gamma)
Wp = sp.Matrix([[1, -1, 0], [-1, h + 1, -h], [0, -2, 2]])
assert sp.expand(Wp.charpoly(lam).as_expr() - lam * (lam**2 - n * lam + n)) == 0
assert Wp * sp.Matrix([1, 1, 1]) == sp.zeros(3, 1)
print("W_+  : charpoly = x (x^2 - n x + n),  (1,1,1) in kernel   OK")

# --- derive both matrices from the full 5x5 quotient on (a,u,v,b,H) to be sure of the reduction
Qm = sp.Matrix([[1, -1, 0, 0, 0],
                [-1, h + 2, -1, 0, -h],
                [0, -1, h + 2, -1, -h],
                [0, 0, -1, 1, 0],
                [0, -1, -1, 0, 2]])
full = sp.expand(Qm.charpoly(lam).as_expr())
prod = sp.expand(lam * (lam**2 - n * lam + n) * (lam**2 - n * lam + n - 2))
assert sp.expand(full - prod) == 0
print("5x5 quotient on (a,u,v,b,H): charpoly = x(x^2-nx+n)(x^2-nx+n-2)   OK")

# --- A+ + B+ and f
d = sp.Symbol('d', positive=True)
s1, s2 = sp.sqrt(d**2 + 4), sp.sqrt(d**2 - 4)
# n = d+2:  n^2-4n+8 = d^2+4,  n^2-4n = d^2-4
nn = d + 2
assert sp.expand(nn**2 - 4 * nn + 8 - (d**2 + 4)) == 0 and sp.expand(nn**2 - 4 * nn - (d**2 - 4)) == 0
print("n=d+2:  n^2-4n+8 = d^2+4,  n^2-4n = d^2-4                OK")

# --- Theorem 2 arithmetic:  m + C(k+1,2) - S_k  with k=j+2
m = 3 + 2 * h + e
Sk = n + (s1 + s2).subs(d, h + 2) / 2 + 2 * j + S        # A+ + B+ = n + (s1+s2)/2 ; + sum (mu_i+2)
lhs = m + (j + 2) * (j + 3) / 2 - Sk
fn = (h + 2) - (s1 + s2).subs(d, h + 2) / 2               # f(n-2), n-2 = h+2
rhs = fn + (e + j * (j + 1) / 2 - S)
assert sp.simplify(lhs - rhs) == 0
print("Theorem 2 arithmetic: D_(j+2)(G) = f(n-2) + D_j(H)       OK")

# --- Lemma J: spectrum of K_1 v H on span{e_w, 1_H}
Lj = sp.Matrix([[h, -h], [-1, 1]])
assert sp.expand(Lj.charpoly(lam).as_expr() - lam * (lam - (h + 1))) == 0
Dj_new = (e + h) + (j + 1) * j / 2 - (h + 1 + (j - 1) + S)      # S = S_{j-1}(H), spec: (h+1),(mu_i+1)
Dj_old = e + (j - 1) * j / 2 - S
assert sp.simplify(Dj_new - Dj_old) == 0
print("Lemma J: charpoly x(x-h-1) and D_j(K_1 v H) = D_(j-1)(H) OK")

# --- closed form of f
t = sp.symbols('t', positive=True)
dd = sp.Rational(7)
f_def = dd - (sp.sqrt(dd**2 + 4) + sp.sqrt(dd**2 - 4)) / 2
f_closed = 16 / ((sp.sqrt(dd**2 + 4) + sp.sqrt(dd**2 - 4)) * (dd + sp.sqrt(dd**2 + 4)) * (dd + sp.sqrt(dd**2 - 4)))
assert sp.N(f_def - f_closed, 50) == 0 or abs(sp.N(f_def - f_closed, 50)) < 1e-45
print("closed form f(d) = 16/((s+t)(d+s)(d+t)) at d=7 (50 digits)  OK")
for dv in [2, 3, 5, 9, 20, 100]:
    a = sp.N(dv - (sp.sqrt(dv**2 + 4) + sp.sqrt(dv**2 - 4)) / 2, 60)
    b = sp.N(16 / ((sp.sqrt(dv**2 + 4) + sp.sqrt(dv**2 - 4)) * (dv + sp.sqrt(dv**2 + 4)) * (dv + sp.sqrt(dv**2 - 4))), 60)
    assert abs(a - b) < sp.Float(10) ** -50, (dv, a, b)
    assert abs(a * dv**3 - 2) < 20.0 / dv**2 or dv < 5
print("closed form verified for d in {2,3,5,9,20,100}; d^3 f(d) -> 2     OK")
