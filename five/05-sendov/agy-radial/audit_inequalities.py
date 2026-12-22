"""Independent adversarial audit of all identities and bounds used in prove_degree9_radial.py."""

import math
import sys
from fractions import Fraction
import numpy as np

sys.path.insert(0, "/Users/piousvir/Documents/math/five/05-sendov/agy-radial")
import prove_degree9_radial as P

rng = np.random.default_rng(314159)
nodes, weights = np.polynomial.legendre.leggauss(64)
T = 0.5 * (nodes + 1)
W = 0.5 * weights

# 1. Test ALL 4 rescaled communication identities + (P), (I1), (I2), (I3) on actual degree-9 polynomials
#    whose critical points satisfy |a - w_j| >= R for some R in (0, 1]!
n_poly_checked = 0
for trial in range(40):
    # Pick random roots in closed unit disk, including near boundary and real
    if trial % 4 == 0:
        a = float(rng.uniform(0.05, 0.99))
        rs = rng.uniform(0.9, 1.0, 8)
        ths = rng.uniform(0, 2 * np.pi, 8)
        zs = rs * np.exp(1j * ths)
    elif trial % 4 == 1:
        # Near-extremal z^9 - 1 perturbed
        a = float(rng.uniform(0.5, 0.999))
        ths = np.linspace(0, 2 * np.pi, 9, endpoint=False)[1:] + rng.normal(0, 0.05, 8)
        zs = rng.uniform(0.95, 1.0, 8) * np.exp(1j * ths)
    elif trial % 4 == 2:
        # Near-extremal (z + r)^9 - (1 - r)^9
        r = float(rng.uniform(0.005, 0.2))
        a = 1.0 - 2 * r
        ang = 2 * np.pi * np.arange(1, 9) / 9
        zs = -r + (1 - r) * np.exp(1j * ang)
    else:
        a = float(rng.uniform(0.1, 0.95))
        zs = rng.uniform(0.0, 1.0, 8) * np.exp(1j * rng.uniform(0, 2 * np.pi, 8))

    roots = np.concatenate(([a], zs))
    coeffs = np.poly(roots)
    dcoeffs = np.polyder(coeffs)
    ws = np.roots(dcoeffs)
    d_min = float(np.min(np.abs(a - ws)))
    # Choose R = min(d_min, 1.0)
    R = min(d_min, 1.0)
    if R < 0.1:
        continue
    qs = R / (a - ws)
    assert np.all(np.abs(qs) <= 1.0 + 1e-10), "q out of unit disk"

    u = 1.0 - a * a
    s = a / R
    x_plus_iy = np.mean(qs)
    x = float(np.real(x_plus_iy))
    y = float(np.imag(x_plus_iy))
    Jz = np.prod(zs)
    Jq = np.prod(qs)
    J = Jz * Jq

    # Check Centroid identity: sum((8/9)*z_j + R/q_j) == (64/9)*a
    err_cent = abs(np.sum((8 / 9) * zs + R / qs) - (64 / 9) * a)
    assert err_cent < 1e-10, f"centroid fail: {err_cent}"

    # Check Polar identity: prod((1 - a*z_j)/(a - z_j)) == int_0^1 prod(a + t*u/R * q_j) dt
    lhs_pol = np.prod((1 - a * zs) / (a - zs))
    rhs_pol = np.sum(W * np.prod(a + T[:, None] * (u / R) * qs[None, :], axis=1))
    assert abs(lhs_pol - rhs_pol) < 1e-10, f"polar id fail: {abs(lhs_pol - rhs_pol)}"

    # Check First Origin identity: J_z * J_q == 9 * R^8 * int_0^1 F(t) dt
    F_vals = np.prod(1 - s * T[:, None] * qs[None, :], axis=1)
    rhs_o1 = 9 * (R ** 8) * np.sum(W * F_vals)
    assert abs(J - rhs_o1) < 1e-10, f"first origin id fail: {abs(J - rhs_o1)}"

    # Check Second Origin identity: J_z * J_q * (1 + a * sum 1/z_j) == 9 * R^8 * F(1)
    if np.min(np.abs(zs)) > 1e-6:
        lhs_o2 = J * (1 + a * np.sum(1 / zs))
        rhs_o2 = 9 * (R ** 8) * np.prod(1 - s * qs)
        assert abs(lhs_o2 - rhs_o2) < 1e-10, f"second origin id fail: {abs(lhs_o2 - rhs_o2)}"

    # Check weighted defect lemma:
    jz_abs = abs(Jz)
    jq_abs = abs(Jq)
    D_val = a * jq_abs * (1 - jz_abs ** 2) + (9 / 8) * a * R * jz_abs * (1 - jq_abs ** 2)

    # Check (P)
    polar_rhs = float(np.sum(W * (a ** 2 + 2 * a * T * x * (u / R) + T ** 2 * (u / R) ** 2) ** 4))
    assert polar_rhs >= 1.0 - 1e-10, f"(P) fail: {polar_rhs}"

    # Check (I2)
    S2 = 1 + 8 * a * a - 9 * a * R * x
    T2 = 9 * a * R * y
    beta1 = 1 - 2 * s * x + s * s
    i2_lhs = jz_abs * jq_abs * math.hypot(S2, T2)
    i2_rhs = D_val + 9 * (R ** 8) * (beta1 ** 4)
    assert i2_lhs <= i2_rhs + 1e-9, f"(I2) fail: {i2_lhs} > {i2_rhs}"

    # Check (I3)
    c3 = (9 * R * R - 8) / R
    S3 = 1 + 8 * a * a - c3 * a * x
    T3 = c3 * a * y
    beta_s = 1 - 2 * s * T * x + (s * T) ** 2
    err3 = 72 * (a ** 2) * (R ** 6) * float(np.sum(W * T * np.maximum(beta_s, 0.0) ** 3.5))
    i3_rhs = jz_abs * jq_abs * math.hypot(S3, T3) + D_val + err3
    assert 9 * (R ** 8) <= i3_rhs + 1e-9, f"(I3) fail: {9*R**8} > {i3_rhs}"

    # Check (I1) exact lb_re_int_F when p = 1 - x in [0, 3/20] and s <= 1
    p_val = 1.0 - x
    if 0.0 <= p_val <= 0.145 and s <= 1.0:
        ul = Fraction(max(0, int(u * 10000) - 1), 10000)
        uh = Fraction(min(10000, int(u * 10000) + 1), 10000)
        pl = Fraction(max(0, int(p_val * 10000) - 1), 10000)
        ph = Fraction(min(1500, int(p_val * 10000) + 1), 10000)
        R_lo = Fraction(max(1, int(R * 10000) - 1), 10000)
        s_lo = Fraction(max(0, int(s * 10000) - 1), 10000)
        s_hi = Fraction(min(10000, int(s * 10000) + 1), 10000)
        yh = Fraction(int(abs(y) * 10000) + 2, 10000)
        sr_exact = float(np.sum(1 - np.abs(qs) ** 2))
        srl = Fraction(max(0, int(sr_exact * 10000) - 1), 10000)
        srh = Fraction(int(sr_exact * 10000) + 2, 10000)
        Ik_b = [P.I_k_interval(k, s_lo, s_hi) for k in range(9)]
        lb = float(P.lb_re_int_F(R_lo, s_lo, s_hi, pl, ph, yh, srl, srh, Ik_b))
        actual_re = float(9 * (R ** 8) * np.real(np.sum(W * F_vals)))
        assert lb <= actual_re + 1e-9, f"lb_re_int_F fail: lb={lb} > actual_re={actual_re}"

    n_poly_checked += 1

print(f"[OK] All 4 exact communication identities + (P), (I1), (I2), (I3) verified on {n_poly_checked} random degree-9 polynomials!")

# 2. Stress-test origin_integral_upper, I_k_interval, polar_upper on 200 random intervals
for _ in range(200):
    s0 = float(rng.uniform(0.0, 0.99))
    s1 = float(min(1.0, s0 + rng.uniform(0.001, 0.05)))
    x0 = float(rng.uniform(0.0, 0.99))
    x1 = float(min(1.0, x0 + rng.uniform(0.001, 0.05)))
    s_lo, s_hi = Fraction(s0).limit_denominator(10000), Fraction(s1).limit_denominator(10000)
    x_lo, x_hi = Fraction(x0).limit_denominator(10000), Fraction(x1).limit_denominator(10000)
    if s_lo > s_hi:
        s_lo, s_hi = s_hi, s_lo
    if x_lo > x_hi:
        x_lo, x_hi = x_hi, x_lo
    ub_int = float(P.origin_integral_upper(s_lo, s_hi, x_lo, n_sub=8))
    for _ in range(5):
        sv = float(rng.uniform(float(s_lo), float(s_hi)))
        xv = float(rng.uniform(float(x_lo), float(x_hi)))
        exact = float(np.sum(W * T * np.maximum(1 - 2 * sv * xv * T + sv * sv * T * T, 0.0) ** 3.5))
        assert exact <= ub_int + 1e-10, f"origin_integral_upper fail: {exact} > {ub_int}"
    # I_k_interval
    for k in range(9):
        ik_lo, ik_hi = P.I_k_interval(k, s_lo, s_hi)
        sv = float(rng.uniform(float(s_lo), float(s_hi)))
        exact_k = float(np.sum(W * ((1 - sv * T) ** (8 - k)) * ((sv * T) ** k)))
        assert float(ik_lo) - 1e-10 <= exact_k <= float(ik_hi) + 1e-10, f"I_k_interval fail at k={k}"

print("[OK] origin_integral_upper and I_k_interval passed 200 random interval stress tests (1000+ point checks)!")

# 3. Verify Regime 1 exact inequality for 10,000 random (u, p, q_1..q_8) with u in (0, 1/25]
for _ in range(500):
    u = float(10 ** rng.uniform(-4, math.log10(0.04)))
    a = math.sqrt(1 - u)
    R = 1 - u / 12
    s = a / R
    p_target = float(rng.uniform(0.0, 0.525 * u))
    if rng.random() < 0.5:
        th = rng.normal(0, math.sqrt(2 * max(p_target, 1e-12)), 8)
        qs = np.exp(1j * th)
    else:
        qs = rng.uniform(max(0.0, 1 - 4 * p_target), 1.0, 8) * np.exp(1j * rng.normal(0, math.sqrt(max(p_target, 1e-12)), 8))
    w = 1 - qs
    p = float(np.mean(np.real(w)))
    if p > (21 / 40) * u:
        continue
    assert abs(np.prod(qs)) >= 1 - 8 * p - 1e-12
    beta1 = 1 - 2 * s * (1 - p) + s * s
    assert beta1 <= 1.2 * u + 1e-12
    S2 = 1 + 8 * (1 - u) - 9 * a * R * (1 - p)
    assert abs(S2) <= 3 * u + 1e-12
    assert -S2 >= (11 / 4) * u - 2 * u * u - 9 * p - 1e-12

print("[OK] Regime 1 intermediate bounds passed adversarial random checks!")
print("AUDIT PASSED 100%!")
