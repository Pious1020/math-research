"""Independent numerical regression via two truncated geometric distributions.

The finite-degree integral is evaluated with mpmath, without using the limiting
integrands or the FLINT evaluator. These are stability checks, not certificates.
"""
from mpmath import mp
from math import comb
import sys


def finite(t, n):
    q = mp.exp(-t)
    y = -mp.expm1(-t)
    geom = [1/y, q/y**2, q*(1+q)/y**3,
            q*(1+q*(4+q))/y**4, q*(1+q*(11+q*(11+q)))/y**5]
    tail = mp.exp(-n*t)
    v = [geom[r]-tail*sum(comb(r,j)*n**(r-j)*geom[j] for j in range(r+1))
         for r in range(5)]
    def std(a, b):
        z, u, w = [a*a*v[j]+2*a*b*v[j+1]+b*b*v[j+2] for j in range(3)]
        return mp.sqrt(w/z - (u/z)**2)
    return std(1, 1)+std(n, -1)


def direct(t, n):
    q = mp.exp(-t)
    def sd(weights):
        m, u, v = (mp.fsum(w*j**k for j, w in enumerate(weights)) for k in range(3))
        return mp.sqrt(v/m-(u/m)**2)
    return sd([(j+1)**2*q**j for j in range(n)])+sd([(n-j)**2*q**j for j in range(n)])


def expectation(n, nodes):
    # Gauss-Legendre with fixed order on geometrically expanding intervals.
    xs, ws = mp.gauss_quadrature(nodes,'legendre')
    pts = [mp.mpf(0),mp.mpf(1)/n]
    while pts[-1] < 192:
        pts.append(2*pts[-1])
    return mp.fsum((b-a)*mp.fsum(w*finite((a+b+(b-a)*x)/2,n)
                                   for x,w in zip(xs,ws))/2
                   for a,b in zip(pts,pts[1:]))/mp.pi


if __name__ == '__main__':
    mp.dps = 70
    for n in (2,3,11,40,129):
        for s in (mp.mpf('0.01'),1,10,100):
            assert abs(direct(mp.mpf(s)/n,n)-finite(mp.mpf(s)/n,n)) < mp.mpf('1e-45')
    k0 = mp.mpf('0.296728562592785147334525328844105692746723747306773522128996007296')
    k2 = mp.mpf('-0.278482546358852307163504400404162727373332448710687826439665534464')
    print("Matched the direct finite sums at 20 points.")
    print("n  E  E-leading  inferred_k2  residual_times_N_cubed")
    for n in (list(map(int,sys.argv[1:])) or [2,8,32,128,512,2048,8192,32768,131072,1048576]):
        e = expectation(n, 36)
        assert abs(e-expectation(n,24)) < mp.mpf('1e-26')
        if n == 2:
            assert abs(e-1) < mp.mpf('1e-35')
        N = mp.mpf(n)+mp.mpf('0.5')
        rem = e-(1+mp.sqrt(3))*mp.log(N)/mp.pi
        second = N**2*(rem-k0)+mp.log(N)/(4*mp.pi)
        print(n, *(mp.nstr(x,21) for x in (e,rem,second,N*(second-k2))), flush=True)
