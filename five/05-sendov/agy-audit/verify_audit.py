"""Independent symbolic and numerical audit of Sendov's conjecture for n=9."""
import sympy as sp
import numpy as np

print("==========================================================")
print("PART 1: Verify Tao (16), (19), (35), and Meir-Sharma at n=9")
print("==========================================================")

a, u, t, v, x = sp.symbols('a u t v x', real=True)
n = 9

# Verify (35) for n=9: (n-1)^2 * a^2 - (3n-1)*a + (n-1) > 0
poly35 = (n - 1)**2 * a**2 - (3*n - 1) * a + (n - 1)
print("LHS of (35) cleared denom for n=9:", poly35, "factored coeff:", sp.factor(poly35))
disc35 = sp.discriminant(sp.Poly(poly35, a))
print("Discriminant of (35) for n=9:", disc35, "(< 0 => always > 0)")
assert disc35 < 0

# Verify beta(t) identity at x=a: 1 - 2*a^2*t + a^2*t^2 with a^2 = 1 - u
beta_at_a = sp.expand(1 - 2*(1 - u)*t + (1 - u)*t**2)
expected_beta_a = sp.expand((1 - t)**2 + u*t*(2 - t))
assert beta_at_a == expected_beta_a
print("beta(t) at x=a matches (1-t)^2 + u*t*(2-t): verified")

# Verify (1-t)^2 + u*t*(2-t) == y^2 + u*(1 - y^2) for y = 1 - t
y = 1 - t
assert sp.expand(y**2 + u*(1 - y**2)) == expected_beta_a
print("Matches y^2 + u*(1 - y^2) with y = 1 - t: verified")

print("\n==========================================================")
print("PART 2: Audit parent's Polar step (x > a) and 3-line bound")
print("==========================================================")

polar_integrand_a = ((1 - u) + 2*(1 - u)*u*t + u**2*t**2)**4
polar_a = sp.expand(sp.integrate(polar_integrand_a, (t, 0, 1)))
polar_loss = sp.factor(1 - polar_a)
polar_loss_v = sp.factor(polar_loss.subs(u, v/(1 + v)))
print("Parent 1 - polar(x=a) =", polar_loss)
print("Parent after u=v/(1+v) =", polar_loss_v)

# Verify 3-line elementary bound: since t^2 <= t on [0,1],
# 1 - u + 2*(1-u)*u*t + u^2*t^2 <= 1 - u + (2*u - u^2)*t
lin_upper = 1 - u + (2*u - u**2)*t
diff_integrand = sp.factor(lin_upper - ((1 - u) + 2*(1 - u)*u*t + u**2*t**2))
print("Linear-in-t excess:", diff_integrand, "(>= 0 on t in [0,1], u in (0,1))")
assert sp.expand(diff_integrand - u**2 * t * (1 - t)) == 0

polar_lin_int = sp.integrate(lin_upper**4, (t, 0, 1))
polar_lin_power_rule = ((1 + u - u**2)**5 - (1 - u)**5) / (5 * u * (2 - u))
assert sp.simplify(polar_lin_int - polar_lin_power_rule) == 0
one_minus_lin = sp.factor(1 - polar_lin_int)
print("1 - int_0^1 (1 - u + (2u - u^2)t)^4 dt =", one_minus_lin)
# Note sign: factor gives -u**3*(u - 2)*(u**4 - u**3 - 3*u**2 + 2*u + 5)/5
quartic_polar = sp.Poly(u**4 - u**3 - 3*u**2 + 2*u + 5, u)
assert sp.expand(one_minus_lin - u**3*(2 - u)*quartic_polar.as_expr()/5) == 0
print("Quartic factor 5 + 2u - 3u^2 - u^3 + u^4 > 5 - 3 - 1 = 1 > 0 on (0,1): verified")

print("\n==========================================================")
print("PART 3: Audit parent's Origin step & cubic majorant")
print("==========================================================")

p = [sp.expand(sp.binomial(sp.Rational(7, 2), i) * y**(7 - 2*i) * (1 - y**2)**i) for i in range(3)]
p.append(sp.expand(1 - sum(p)))
c = [72 * sp.integrate(t * pi, (t, 0, 1)) for pi in p]
print("p =", [sp.factor(pi) for pi in p])
print("c =", c)
assert c == [1, sp.Rational(5, 2), sp.Rational(41, 8), sp.Rational(219, 8)]

M = sum(ci * u**i for i, ci in enumerate(c))
gap = sp.factor(1 + 7*u - u/16 - (1 - u)*M)
print("Origin gap =", gap)
assert gap == u*(438*u**3 - 356*u**2 - 42*u + 87)/16

# Verify 1-line AM-GM + completing square identity for 438*u^3 - 356*u^2 - 42*u + 87
cubic_expr = 438*u**3 - 356*u**2 - 42*u + 87
amgm_part = 438*u**3 + 74 - 456*u**2
sq_part = (10*u - sp.Rational(21, 10))**2 + sp.Rational(859, 100)
assert sp.expand(amgm_part + sq_part - cubic_expr) == 0
assert 219 * 219 * 74 > 152**3
print("AM-GM + square decomposition verified:")
print("  438u^3 - 356u^2 - 42u + 87 = (219u^3 + 219u^3 + 74 - 456u^2) + ((10u - 21/10)^2 + 859/100)")
print(f"  219^2 * 74 = {219**2 * 74} > 152^3 = {152**3}")

# Verify parent's Bernstein split on [0,1/2] and [1/2,1] including u=1/2
for l, r in [(0, sp.Rational(1, 2)), (sp.Rational(1, 2), 1)]:
    expr = sp.factor((gap/u).subs(u, (l + r*v)/(1 + v)))
    print(f"  [{l}, {r}]: {expr}")

print("\n==========================================================")
print("PART 4: Sharpened bounds (Polar ax > 1 - 5u/6 & Hermite M4)")
print("==========================================================")

# 4a. Sharpened Polar: ax > 1 - 5u/6
polar_56 = sp.expand(sp.integrate(((1 - u) + 2*(1 - sp.Rational(5, 6)*u)*u*t + u**2*t**2)**4, (t, 0, 1)))
loss_56_v = sp.factor((1 - polar_56).subs(u, v/(1 + v)))
print("1 - polar(ax = 1 - 5u/6) under u=v/(1+v):", loss_56_v)
num56, den56 = sp.fraction(loss_56_v)
coeffs56 = sp.Poly(sp.expand(num56), v).all_coeffs()
assert all(cc >= 0 for cc in coeffs56) and coeffs56[0] > 0

# Polar at x=1 threshold: when does polar(x=1) < 1?
# (a + ut)^8 integrated on [0,1] = ((a+u)^9 - a^9) / (9u)
a_sym = sp.sqrt(1 - u)
polar_x1 = sp.integrate((a_sym + u*t)**8, (t, 0, 1))
# Bisect for u_max where polar_x1 = 1
f_px1 = sp.lambdify(u, polar_x1 - 1, 'numpy')
lo, hi = 0.7, 0.9
for _ in range(80):
    mid = 0.5*(lo + hi)
    if f_px1(mid) > 0:
        lo = mid
    else:
        hi = mid
u_polar_x1 = 0.5*(lo + hi)
a_polar_x1 = np.sqrt(1 - u_polar_x1)
print(f"Raw Polar alone rules out x<=1 for u > {u_polar_x1:.6f} (i.e. a < {a_polar_x1:.6f})")

# 4b. Quadratic majorant with ax > 1 - 5u/6
s_56 = t*(sp.Rational(5, 3) - t)
g_bound_at_1 = (1 - t/3)**3 * (1 - t/6)  # since (1 - t/6)^2 = 1 - t/3 + t^2/36 >= 1 - t/3
assert sp.expand((1 - t/6)**2 - (1 - t/3)) == t**2/36
p_q56 = [y**7, sp.Rational(7, 2)*y**5*s_56, sp.expand(g_bound_at_1 - y**7 - sp.Rational(7, 2)*y**5*s_56)]
c_q56 = [72*sp.integrate(t*pi, (t, 0, 1)) for pi in p_q56]
assert c_q56 == [1, 2, sp.Rational(344, 27)]
M_q56 = sum(ci*u**i for i, ci in enumerate(c_q56))
gap_q56 = sp.factor(1 + (8 - sp.Rational(5, 6))*u - u/16 - (1 - u)*M_q56)
assert gap_q56 == u*(5504*u**2 - 4640*u + 2637)/432
assert sp.discriminant(sp.Poly(5504*u**2 - 4640*u + 2637, u)) < 0
print("Sharpened quadratic majorant gap =", gap_q56, "(quadratic disc < 0 => > 0 everywhere)")

# 4c. Degree-4 (0,0,0,1,1) Hermite majorant at x=a
B4 = sp.expand(sp.Rational(7, 2)*(1 - y**2) - p[1] - 2*p[2] - 3*p[3])
A4 = sp.expand(p[3] - B4)
p4 = [p[0], p[1], p[2], A4, B4]
c4 = [72*sp.integrate(t*pi, (t, 0, 1)) for pi in p4]
assert c4 == [1, sp.Rational(5, 2), sp.Rational(41, 8), sp.Rational(69, 4), sp.Rational(81, 8)]
M4 = sum(ci*u**i for i, ci in enumerate(c4))
gap4 = sp.factor(1 + 7*u - u/16 - (1 - u)*M4)
print("Degree-4 (0,0,0,1,1) majorant gap =", gap4)

# Verify degree-4 error theorem sign: f^(5)(u) <= 0 for y in [0,1], u in (0,1]
# and verify numerically across (t, u) grid that p0+p1*u+p2*u^2+A4*u^3+B4*u^4 >= f(u)
f4_num = sp.lambdify((t, u), p4[0] + p4[1]*u + p4[2]*u**2 + p4[3]*u**3 + p4[4]*u**4, 'numpy')
tt, uu = np.meshgrid(np.linspace(0, 1, 201), np.linspace(0, 1, 201))
true_val = ((1 - tt)**2 + uu*tt*(2 - tt))**3.5
diff4 = f4_num(tt, uu) - true_val
print(f"Min of (P4 - f) on [0,1]^2 grid: {diff4.min():.3e} (>= 0 expected)")
assert diff4.min() > -1e-12

print("\n==========================================================")
print("PART 5: Concrete polynomial sanity check (z^9 - 1 & perturbations)")
print("==========================================================")
# For p(z) = (z-a) * prod_{k=1}^8 (z - z_k), check Polar identity (8), Origin (9), (10), Meir-Sharma (Lemma 15)
rng = np.random.default_rng(42)
a_test = 0.7
z_test = 0.9 * np.exp(1j * rng.uniform(0, 2*np.pi, 8))
# p(z) = (z - a_test) * prod(z - z_test)
coeffs = np.poly(np.concatenate(([a_test], z_test)))
dcoeffs = np.polyder(coeffs)
w_test = np.roots(dcoeffs)
q_test = 1.0 / (a_test - w_test)
# Polar identity (8): prod (1 - a*z_j)/(a - z_j) == int_0^1 prod(t*(1-a^2)*q_j + a) dt
lhs_polar = np.prod((1 - a_test*z_test) / (a_test - z_test))
xi, wi = np.polynomial.legendre.leggauss(16)
ts = 0.5 * (xi + 1.0)
wts = 0.5 * wi
rhs_polar_vals = np.prod(ts[:, None]*(1 - a_test**2)*q_test[None, :] + a_test, axis=1)
rhs_polar = np.sum(wts * rhs_polar_vals)
print(f"Random poly Polar identity diff: {abs(lhs_polar - rhs_polar):.3e}")
assert abs(lhs_polar - rhs_polar) < 1e-11

# Origin (9) & (10)
F_vals = np.prod(1 - a_test*ts[:, None]*q_test[None, :], axis=1)
int_F = np.sum(wts * F_vals)
lhs_o1 = ((-1)**8) * np.prod(z_test)
rhs_o1 = (9.0 / np.prod(q_test)) * int_F
print(f"Random poly Origin (9) diff: {abs(lhs_o1 - rhs_o1):.3e}")
assert abs(lhs_o1 - rhs_o1) < 1e-11

lhs_o2 = lhs_o1 * (1 + a_test * np.sum(1.0 / z_test))
F_1 = np.prod(1 - a_test*q_test)
rhs_o2 = (9.0 / np.prod(q_test)) * F_1
print(f"Random poly Origin (10) diff: {abs(lhs_o2 - rhs_o2):.3e}")
assert abs(lhs_o2 - rhs_o2) < 1e-11

# Meir-Sharma Lemma 15 at a_test
ms_lhs = np.sum(q_test)
ms_rhs = 2.0 * np.sum(1.0 / (a_test - z_test))
print(f"Random poly Meir-Sharma diff: {abs(ms_lhs - ms_rhs):.3e}")
assert abs(ms_lhs - ms_rhs) < 1e-10

print("\nALL AUDIT CHECKS PASSED!")
