"""Independent pure-stdlib exact audit of five/05-sendov/proof.md (sections 2-4, 6).

Uses only Python standard library (`fractions.Fraction`, `json`, `math`, `pathlib`)
to independently verify every algebraic identity, scalar inequality, divisibility,
and Möbius positivity certificate against ../radial.json.
"""
from __future__ import annotations

from fractions import Fraction
import json
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
RADIAL_JSON = HERE.parent / "radial.json"


# --- Minimal exact univariate polynomial helpers over Fraction (low-degree first) ---

def poly_trim(p: list[Fraction]) -> list[Fraction]:
    out = list(p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_add(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i, c in enumerate(a):
        out[i] += c
    for i, c in enumerate(b):
        out[i] += c
    return poly_trim(out)


def poly_sub(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    return poly_add(a, [-c for c in b])


def poly_scale(a: list[Fraction], s: Fraction) -> list[Fraction]:
    return poly_trim([c * s for c in a])


def poly_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    if (len(a) == 1 and a[0] == 0) or (len(b) == 1 and b[0] == 0):
        return [Fraction(0)]
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca == 0:
            continue
        for j, cb in enumerate(b):
            out[i + j] += ca * cb
    return poly_trim(out)


def poly_pow(a: list[Fraction], e: int) -> list[Fraction]:
    res = [Fraction(1)]
    base = list(a)
    while e > 0:
        if e & 1:
            res = poly_mul(res, base)
        base = poly_mul(base, base)
        e >>= 1
    return res


def poly_eval(p: list[Fraction], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly_deg(p: list[Fraction]) -> int:
    tp = poly_trim(p)
    return len(tp) - 1


def poly_shift_div_u(p: list[Fraction], power: int) -> list[Fraction]:
    tp = poly_trim(p)
    assert len(tp) > power, f"Polynomial too short to divide by u^{power}"
    for i in range(power):
        assert tp[i] == 0, f"Coefficient of u^{i} is {tp[i]}, expected 0"
    return tp[power:]


# --- Bivariate polynomial in (u, t): list indexed by t-degree of u-polynomials ---

BivPoly = list[list[Fraction]]


def biv_const(p: list[Fraction]) -> BivPoly:
    return [poly_trim(p)]


def biv_t() -> BivPoly:
    return [[Fraction(0)], [Fraction(1)]]


def biv_trim(p: BivPoly) -> BivPoly:
    out = [poly_trim(c) for c in p]
    while len(out) > 1 and out[-1] == [Fraction(0)]:
        out.pop()
    return out


def biv_add(a: BivPoly, b: BivPoly) -> BivPoly:
    n = max(len(a), len(b))
    out = [[Fraction(0)] for _ in range(n)]
    for i, c in enumerate(a):
        out[i] = poly_add(out[i], c)
    for i, c in enumerate(b):
        out[i] = poly_add(out[i], c)
    return biv_trim(out)


def biv_sub(a: BivPoly, b: BivPoly) -> BivPoly:
    return biv_add(a, [poly_scale(c, Fraction(-1)) for c in b])


def biv_scale(a: BivPoly, s: Fraction) -> BivPoly:
    return biv_trim([poly_scale(c, s) for c in a])


def biv_mul(a: BivPoly, b: BivPoly) -> BivPoly:
    out = [[Fraction(0)] for _ in range(len(a) + len(b) - 1)]
    for i, ca in enumerate(a):
        if ca == [Fraction(0)]:
            continue
        for j, cb in enumerate(b):
            if cb == [Fraction(0)]:
                continue
            out[i + j] = poly_add(out[i + j], poly_mul(ca, cb))
    return biv_trim(out)


def biv_pow(a: BivPoly, e: int) -> BivPoly:
    res = biv_const([Fraction(1)])
    base = list(a)
    while e > 0:
        if e & 1:
            res = biv_mul(res, base)
        base = biv_mul(base, base)
        e >>= 1
    return res


def biv_int_t_01(a: BivPoly) -> list[Fraction]:
    res = [Fraction(0)]
    for i, coeff_u in enumerate(a):
        res = poly_add(res, poly_scale(coeff_u, Fraction(1, i + 1)))
    return res


def mobius_transform(p: list[Fraction], l: Fraction, r: Fraction) -> list[Fraction]:
    """Compute q(v) = (1+v)^m * p((l + r*v)/(1+v)) where m = deg(p)."""
    tp = poly_trim(p)
    m = len(tp) - 1
    lin_num = [l, r]          # l + r*v
    lin_den = [Fraction(1), Fraction(1)]  # 1 + v
    out = [Fraction(0)]
    for i, c in enumerate(tp):
        if c == 0:
            continue
        term = poly_mul(poly_pow(lin_num, i), poly_pow(lin_den, m - i))
        out = poly_add(out, poly_scale(term, c))
    return poly_trim(out)


def to_bernstein(p: list[Fraction], l: Fraction, r: Fraction) -> list[Fraction]:
    """Bernstein coefficients b_j such that p(l+(r-l)*s) = sum b_j C(m,j) s^j (1-s)^(m-j)."""
    q = mobius_transform(p, l, r)
    m = poly_deg(p)
    assert len(q) == m + 1
    return [q[j] / comb(m, j) for j in range(m + 1)]


def build_polar_and_origin(k: Fraction):
    u = [Fraction(0), Fraction(1)]
    T = [Fraction(1), -k]                # 1 - k*u
    A = [Fraction(1), Fraction(-1)]      # 1 - u
    C = [Fraction(1), -9 * k]            # 9*T - 8 = 1 - 9*k*u
    h = [Fraction(1), Fraction(-5, 6), Fraction(1, 14)]  # 1 - 5u/6 + u^2/14
    one_minus_h = poly_sub([Fraction(1)], h)

    t = biv_t()
    one_minus_t = biv_sub(biv_const([Fraction(1)]), t)
    Y = biv_pow(one_minus_t, 2)
    d_inner = biv_sub(
        biv_const([Fraction(5, 3), Fraction(-1, 7)]),
        biv_scale(t, Fraction(1) - k),
    )
    d = biv_mul(t, d_inner)
    D = biv_add(Y, d)

    # Check algebraic identities used in section 6
    # 1 - 2*h*t + (1-(1-k)*u)*t^2 == Y + u*d
    beta_hat = biv_add(
        biv_sub(biv_const([Fraction(1)]), biv_mul(biv_scale(biv_const(h), Fraction(2)), t)),
        biv_mul(biv_const([Fraction(1), -(Fraction(1) - k)]), biv_pow(t, 2)),
    )
    assert biv_sub(beta_hat, biv_add(Y, biv_mul(biv_const(u), d))) == [[Fraction(0)]]

    # Polar numerator: T^4 - int_0^1 (T*(A + 2*h*u*t) + u^2*t^2)^4 dt
    TA = biv_const(poly_mul(T, A))
    two_Thu = biv_const(poly_mul(poly_scale(T, Fraction(2)), poly_mul(h, u)))
    u2t2 = biv_mul(biv_const(poly_pow(u, 2)), biv_pow(t, 2))
    polar_base = biv_add(biv_add(TA, biv_mul(two_Thu, t)), u2t2)
    polar_int = biv_int_t_01(biv_pow(polar_base, 4))
    polar_num = poly_sub(poly_pow(T, 4), polar_int)

    # Origin J_*(u)
    P0 = biv_pow(one_minus_t, 7)
    P1 = biv_scale(biv_mul(biv_pow(one_minus_t, 5), d), Fraction(7, 2))
    P2 = biv_scale(biv_mul(biv_pow(one_minus_t, 3), biv_pow(d, 2)), Fraction(35, 8))
    D_bound = biv_scale(biv_mul(biv_pow(D, 3), biv_add(biv_const([Fraction(1)]), D)), Fraction(1, 2))
    P3 = biv_sub(biv_sub(biv_sub(D_bound, P0), P1), P2)

    interp = biv_add(
        biv_add(P0, biv_mul(biv_const(u), P1)),
        biv_add(biv_mul(biv_const(poly_pow(u, 2)), P2), biv_mul(biv_const(poly_pow(u, 3)), P3)),
    )
    J_star = poly_scale(biv_int_t_01(biv_mul(t, interp)), Fraction(72))

    # W_0 = 1 + 8*A - C*h + (9*k - 1)*u^4*(1 - h)
    W_0 = poly_add(
        poly_sub(poly_add([Fraction(1)], poly_scale(A, Fraction(8))), poly_mul(C, h)),
        poly_mul(poly_scale(poly_pow(u, 4), 9 * k - 1), one_minus_h),
    )
    # B = (1 - h^2*(1 + (1-k)*u)) / 16
    B = poly_scale(
        poly_sub([Fraction(1)], poly_mul(poly_pow(h, 2), [Fraction(1), Fraction(1) - k])),
        Fraction(1, 16),
    )
    origin_num = poly_sub(
        poly_sub(poly_sub(poly_scale(poly_pow(T, 4), Fraction(9)), W_0), B),
        poly_mul(poly_mul(A, poly_pow(T, 3)), J_star),
    )
    return polar_num, origin_num, J_star, W_0, B


def check_scalar_facts(k: Fraction) -> None:
    print("== Scalar inequalities (sections 2, 3, 4, 6) ==")
    # Section 2: (1-k)^4 > 1/9
    lhs = (1 - k) ** 4
    assert lhs > Fraction(1, 9)
    print(f"  (1-k)^4 = {float(lhs):.10f} > 1/9 = {float(Fraction(1,9)):.10f}  [margin {float(lhs - Fraction(1,9)):.6f}]")

    # Section 3: 1/9 < k < 4/27 and 81*k < 17 and R > 8/9
    assert Fraction(1, 9) < k < Fraction(4, 27)
    assert 81 * k < 17
    assert 1 - k > Fraction(64, 81)
    assert Fraction(9, 8) * (1 - k) > 0
    print(f"  1/9={float(Fraction(1,9)):.6f} < k={float(k):.6f} < 4/27={float(Fraction(4,27)):.6f}")
    print(f"  17 - 81k = {17 - 81*k} = {float(17 - 81*k):.6f} > 0")
    print(f"  min T = 1 - k = {1-k} > 64/81 = {Fraction(64,81)} (diff {1-k-Fraction(64,81)} = {float(1-k-Fraction(64,81)):.6f})")

    # Section 4: 32a^2 - 13a + 4 > 0
    disc = (-13) ** 2 - 4 * 32 * 4
    assert disc == -343 < 0
    print(f"  disc(32a^2-13a+4) = {disc} < 0")

    # Section 6: h in [5/21, 1], d/(t) >= 11/21 + k > 0, C'(1) + 4(9k-1) = 27k-4 < 0
    h1 = Fraction(1) - Fraction(5, 6) + Fraction(1, 14)
    assert h1 == Fraction(5, 21) and h1 > 0
    d_min_factor = Fraction(5, 3) - Fraction(1, 7) - (1 - k)
    assert d_min_factor == Fraction(11, 21) + k and d_min_factor > 0
    print(f"  h(1) = {h1} > 0, min(d/t) = {d_min_factor} = {float(d_min_factor):.6f} > 0")
    print(f"  27k - 4 = {27*k - 4} = {float(27*k - 4):.6f} < 0")


def check_origin_u_coeff_symbolic_in_k() -> None:
    print("== Symbolic-in-k check of linear coefficient in origin numerator ==")
    # Check at k = 0 and k = 1 (linear in k? actually check polynomial degree in k via 6 points)
    # Wait: T^4 has degree 4 in k, so u^1 coefficient has degree <= 1 in k! Check at k=0, 1/10, 98/681.
    for kt in [Fraction(0), Fraction(1, 10), Fraction(98, 681)]:
        _, org_num, _, _, _ = build_polar_and_origin(kt)
        assert org_num[0] == 0
        expected = (98 - 681 * kt) / 16
        assert org_num[1] == expected, f"at k={kt}: got {org_num[1]}, expected {expected}"
    print("  Constant term == 0 and u^1 coeff == (98 - 681k)/16 verified at k=0, 1/10, 98/681.")


def check_certificates(k: Fraction) -> None:
    print("== Polynomial positivity & comparison with radial.json ==")
    polar_num, origin_num, J_star, _, _ = build_polar_and_origin(k)
    P = poly_shift_div_u(polar_num, 3)
    O = poly_shift_div_u(origin_num, 2)
    assert poly_deg(P) == 13, f"deg(P) = {poly_deg(P)}"
    assert poly_deg(O) == 9, f"deg(O) = {poly_deg(O)}"
    print(f"  P(u): divisible by u^3, degree = {poly_deg(P)}")
    print(f"  O(u): divisible by u^2, degree = {poly_deg(O)}")

    # Check minimum values on dense rational grid (for insight into slack)
    min_P = min((poly_eval(P, Fraction(i, 1000)), Fraction(i, 1000)) for i in range(1001))
    min_O = min((poly_eval(O, Fraction(i, 1000)), Fraction(i, 1000)) for i in range(1001))
    print(f"  min P on grid [0,1]: {float(min_P[0]):.8f} at u={float(min_P[1]):.3f}")
    print(f"  min O on grid [0,1]: {float(min_O[0]):.8f} at u={float(min_O[1]):.3f}")

    # Verify exact Möbius transforms and cross-check radial.json
    ref = json.loads(RADIAL_JSON.read_text())
    assert Fraction(ref["k"]) == k

    specs = [
        ("polar", P, Fraction(0), Fraction(1)),
        ("origin", O, Fraction(0), Fraction(1, 2)),
        ("origin", O, Fraction(1, 2), Fraction(1)),
    ]
    assert len(ref["certificates"]) == 3
    for (name, poly, l, r), rec in zip(specs, ref["certificates"]):
        assert rec["name"] == name
        assert Fraction(rec["left"]) == l and Fraction(rec["right"]) == r
        q = mobius_transform(poly, l, r)
        assert len(q) == poly_deg(poly) + 1
        assert all(c > 0 for c in q), f"Nonpositive coefficient in {name} [{l},{r}]: {q}"

        # Compare exact values against radial.json
        den = rec["denominator"]
        assert den > 0
        ref_q = [Fraction(c, den) for c in rec["coefficients_low_first"]]
        assert q == ref_q, f"Mismatch with radial.json for {name} [{l},{r}]"

        # Independent check: min Bernstein coefficient & endpoint values
        b = to_bernstein(poly, l, r)
        assert all(c > 0 for c in b)
        assert poly_eval(poly, l) == q[0] and q[0] > 0
        assert poly_eval(poly, r) == q[-1] and q[-1] > 0
        print(
            f"  PASS {name} [{l}, {r}]: deg={poly_deg(poly)}, all {len(q)} coeffs > 0, "
            f"exact match radial.json, min_Bernstein={float(min(b)):.6e}"
        )


def check_section5_note() -> None:
    """Verify P(u) and O(u) also handle section 3-4 formula for k=0 (sanity cross-check)."""
    print("== Cross-check k=0 linear terms (sanity) ==")
    # With k=0, T=1, A=1-u, C=1, h=1-5u/6+u^2/14
    polar_num, origin_num, _, _, _ = build_polar_and_origin(Fraction(0))
    assert polar_num[0] == polar_num[1] == polar_num[2] == 0
    assert origin_num[0] == 0 and origin_num[1] == Fraction(98, 16)
    print(f"  At k=0: polar_num u^3 coeff = {float(polar_num[3]):.6f}, origin_num u^1 coeff = {origin_num[1]}")


def main() -> None:
    k = Fraction(98, 681)
    check_scalar_facts(k)
    check_origin_u_coeff_symbolic_in_k()
    check_certificates(k)
    check_section5_note()
    print("ALL INDEPENDENT EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
