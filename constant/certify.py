"""Enclose the first two constants for real critical points of a Gaussian Kac polynomial.

Only dependency is python-flint. All quadrature, endpoints and tail radii use balls.
See critical-points.md for the exact integrals and truncation bounds.
"""
from argparse import ArgumentParser
from flint import arb, acb, ctx
import flint


def near_origin(s, analytic, plus, order):
    # M_j = int_0^1 x^j w(x) exp(-s*x) dx. Kummer transformation.
    a = 3 if plus else 1
    e = (-s).exp()
    b = acb(1) / 3
    values = []
    for j in range(3):
        values.append(b * e * s.hypgeom_1f1(4 - a, 4 + j))
        b = b * (a + j) / (4 + j)
    m, m1, m2 = values
    v = (m2 / m - (m1 / m)**2).sqrt(analytic=analytic)
    if order == 0:
        return v
    if plus:
        q, qp, qpp = e * (s - 2), e * (3 - s), e * (s - 4)
    else:
        q, qp, qpp = -s - 2, -1, 0
    return (qpp + 2*qp*m1/m + q*(2*(m1/m)**2 - m2/m)) / (48*m*v)


def away(s, analytic, plus, order):
    # R = s^3 M_0. Q = 24 s^2 [t^2] R(s,t).
    e = (-s).exp()
    ss = s*s
    if plus:
        r, rp, rpp = 2-e*(ss+2*s+2), e*ss, e*(2*s-ss)
    else:
        r, rp, rpp = ss-2*s+2-2*e, 2*s-2+2*e, 2-2*e
    v = (3+ss*(rpp/r-(rp/r)**2)).sqrt(analytic=analytic)
    if order == 0:
        return v/s
    if plus:
        q = e*ss*s*(s-2)
        qp = e*ss*(-ss+6*s-6)
        qpp = e*s*(ss*s-10*ss+24*s-12)
    else:
        q, qp, qpp = -ss*s*(s+2), -ss*(4*s+6), -12*s*(s+1)
    return s*(qpp-2*qp*rp/r+q*(2*(rp/r)**2-rpp/r))/(48*r*v)


def rational_tail(u, analytic, order):
    # Compactification u=1/s after dropping exp(-s) at s >= T.
    d = 1-2*u+2*u*u
    r = 3+(4*u-2)/(d*d)
    v = r.sqrt(analytic=analytic)
    if order == 0:
        return (-4+u*(16+u*(-16+8*u)))/(d*d*(v+1))
    w = 1+2*u+6*u*u
    f = (2*u*u+2*u-1)*(12*u**3-12*u*u+4*u-1)/d**3
    # (w^2 r-f^2)/u^3 times d^6, in descending order.
    poly = 0
    for c in (6912,-36864,99840,-174336,217728,-205568,152896,-94528,
              51584,-24544,9392,-2608,452,-32):
        poly = poly*u+c
    return poly/(24*d**6*v*(w*v+f))


def enclose(digits, cutoff=None, split=4):
    ctx.dps = digits + 32
    tol = arb(10)**(-digits-14)
    t = cutoff or (3*digits+80)
    assert t >= 64 and 2 <= split <= 6
    pi = arb.pi()
    rt3 = arb(3).sqrt()
    log4 = arb(4).log()
    print(f"python-flint {flint.__version__}, {ctx.prec} bits, cutoff {t}, split {split}")

    def integrate(fun, a, b):
        z = acb.integral(fun, a, b, rel_tol=tol, abs_tol=tol, eval_limit=300000)
        if not z.is_finite() or not z.imag.contains(0):
            raise ArithmeticError(f"Quadrature failure on [{a},{b}]")
        return z.real

    out = []
    for order in (0,2):
        parts = []
        for plus in (True, False):
            val = integrate(lambda s, a: near_origin(s,a,plus,order), 0, split)
            start = split
            while start < t:
                end = min(2*start, t)
                val += integrate(lambda s,a: away(s,a,plus,order), start, end)
                start = end
            if order == 0:
                val -= (rt3 if plus else 1)*arb(t).log()
            elif not plus:
                val += (arb(t*t-1)/48+arb(t-1)/12+arb(t).log()/4)
            if not plus:
                val += integrate(lambda u,a: rational_tail(u,a,order), 0, arb(1)/t)
            radius = 10**7 * arb(t)**8 * arb(-t).exp()
            val += arb(0, radius)
            print(("+" if plus else "-"), order, val, flush=True)
            parts.append(val)
        if order == 0:
            ans = (sum(parts) + pi/6 + rt3*arb(12).log()/2 + log4)/pi
        else:
            ans = (sum(parts) + arb(1)/16 - log4/4)/pi
        scale = 10**digits
        floor = (ans*scale).floor().unique_fmpz()
        if floor is None:
            raise ArithmeticError("Could not determine a common decimal prefix")
        assert ans > arb(floor)/scale and ans < arb(floor+1)/scale
        print(f"constant {order} = {ans}")
        print(f"strict bounds: {floor} < 10^{digits} * constant_{order} < {floor+1}", flush=True)
        out.append(ans)
    return out


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("--digits", type=int, default=80)
    ap.add_argument("--cutoff", type=int)
    ap.add_argument("--split", type=int, default=4)
    args = ap.parse_args()
    enclose(args.digits, args.cutoff, args.split)
