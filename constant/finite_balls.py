"""An independent finite-n check of both constants, using no limiting integrals.

Only requires python-flint.  All calculations up to the comparison with the
claimed prefixes use finite weighted geometric distributions at integer degrees.
"""
from math import comb
from pathlib import Path
from argparse import ArgumentParser
import re
from flint import arb, acb, ctx


def speed(m, a, b, analytic):
    # Standard deviation of X with weights proportional to (a+bX)^2.
    z, u, w = (a*a*m[i] + 2*a*b*m[i+1] + b*b*m[i+2] for i in range(3))
    return (w/z-(u/z)**2).sqrt(analytic=analytic)


def near(s, analytic, n):
    # For |Im(s)| < 1, all terms of the variance numerator have phases
    # in a sector of width < 2 and the denominator has the same property.
    # The proof in independent.md bounds each speed by one on this strip.
    if analytic or s.real.rad() > arb('0.00001') or s.imag.rad() > arb('0.00001'):
        if s.imag.abs_upper() < 1:
            return acb(arb(0, 2), arb(0, 2))
        return acb(arb.nan(), arb.nan())
    # Up to exp(s) or exp(s/n), common factors irrelevant for speed,
    # the r-th signed derivative of E(s) = int_0^1 exp(-s*x) dx.
    # The ratio E(s)/E(s/n) is sum_j exp(-s*j/n)/n, j=0,...,n-1.
    def moment(u, r):
        return u.hypgeom_1f1(1, r+2)/(r+1)
    v = [moment(s/n, i)/n**i for i in range(5)]
    m = []
    for r in range(5):
        num = moment(s, r) - sum(comb(r,i)*m[i]*v[r-i] for i in range(r))
        m.append(num/v[0])
    return speed(m, 1, n, analytic) + speed(m, 1, -1, analytic)


def far(t, analytic, n):
    # P = (1-q)^3 sum (j+1)^2 q^j, R = (1-q) sum (1-j/n)^2 q^j.
    # Differentiate these finite rational formulas at fixed n, with
    # D1 = (1-q) d/dt and D2 = (1-q)^2 d^2/dt^2.
    e = (-(n*t)).exp()
    q = (-t).exp()
    x = -(-t).expm1()
    z = n*x
    inv = 1/z
    a = z*z + 2*z + 1+q
    a1 = 2*z*q*(z+1)-q*x
    a2 = 2*q*q*z*z - 2*(z+1)*q*z*x+q*x*x
    p = 1+q-e*a
    p1 = -q*x-e*(a1-z*a)
    p2 = q*x*x-e*(a2-2*z*a1+z*z*a)
    r = 1-2*q*inv + q*(1+q)*(1-e)*inv**2
    r1 = q*inv*(2+e*(1+q)-(1+3*q)*(1-e)*inv)
    r2 = q*((3*q*q+8*q+1)*(1-e)*inv**2 - 2*(1+q+e*(1+3*q))*inv - e*(1+q))
    plus = (3*q+p2/p-(p1/p)**2).sqrt(analytic=analytic)
    minus = (q+r2/r-(r1/r)**2).sqrt(analytic=analytic)
    return (plus+minus)/x


def regression():
    for n in (2,3,7,20,101):
        for s in (arb('0.1'), arb(1), arb(3)):
            t = s/n
            low = near(acb(s), False, n)
            high = far(acb(t), False, n)/n
            m = [sum((arb(j)/n)**r*(-j*t).exp() for j in range(n)) for r in range(5)]
            direct = speed(list(map(acb,m)),1,n,False)+speed(list(map(acb,m)),1,-1,False)
            assert high.overlaps(low) and high.overlaps(direct) and low.overlaps(direct)
            assert low.is_finite() and high.is_finite()
    print("Both finite recurrences matched direct sums at 15 test points.",flush=True)


def evaluate(n, digits):
    tol = arb(10)**(-digits)

    def segment(fun, start, end):
        value = acb.integral(fun, start, end, abs_tol=tol, rel_tol=tol,
                            eval_limit=300000, depth_limit=80)
        if not value.is_finite() or not value.imag.contains(0):
            raise ArithmeticError((n, start, end, value))
        return value.real

    val = segment(lambda x,a: near(x,a,n), 0, 1)
    for k in (1,2,4):
        val += segment(lambda x,a: near(x,a,n), k, 2*k)
    left = arb(8)/n
    endpoint = 5*digits+40
    while left < endpoint:
        # Rescale every segment to [1,2] to avoid loss of relative scale.
        val += segment(lambda x,a: left*far(x*left,a,n), 1, 2)
        left *= 2
    # For t >= log 2 each normalized second moment is at most
    # q sum_{j>=1} j^2 (j+1)^2 / 2^(j-1) = 416 q < 1024 q.
    # Sum the two standard-deviation tails and divide by pi.
    val += arb(0, 128*(-left/2).exp())
    return val/arb.pi()


def main(power, digits):
    ctx.dps = digits+35
    regression()
    e2 = evaluate(2,min(digits,55))
    assert e2.contains(1)
    print("Exact check at degree 2",e2,flush=True)
    samples = []
    for p in (power,power+1):
        n = 2**p
        N = arb(n)+arb(1)/2
        e = evaluate(n,digits)
        print(f"n=2^{p} = {n}", flush=True)
        print("E",e,flush=True)
        excess = e - (1+arb(3).sqrt())*N.log()/arb.pi()
        print("Leading excess",excess,flush=True)
        samples.append((N,excess + N.log()/(4*arb.pi()*N*N)))
    (N,r),(M,s) = samples
    k = (M*M*s-N*N*r)/(M*M-N*N)
    ell = (r-s)/(1/(N*N)-1/(M*M))
    print("Two-degree K estimate",k)
    print("Two-degree L estimate",ell)
    # Up to this point nothing from either the derivation or certify.py has
    # been used except the stated leading and first logarithmic terms.
    raw = Path(__file__).with_name("certify.log").read_text()
    claimed = re.findall(r'constant [02] = (\[[^\n]+\])',raw)
    assert len(claimed)==2
    for name, x, ref in zip(('K','L'),(k,ell), claimed):
        delta = x-arb(ref)
        print(name, "estimate minus previously computed limit",delta)
        common = 0
        for d in range(1,110):
            a = (x*10**d).floor().unique_fmpz()
            b = (arb(ref)*10**d).floor().unique_fmpz()
            if a is None or a!=b:
                break
            common = d
        print(name, "matching decimal places (tested up to 109)",common)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--power',type=int,default=192)
    p.add_argument('--digits',type=int,default=235)
    args=p.parse_args()
    main(args.power,args.digits)
