# E N(p_n') exactly via Kac-Rice, as (2/pi) int_0^inf [sigma_n(s)+sigmatilde_n(s)] ds
import numpy as np
from mpmath import mp, mpf, quad, sqrt, exp, log, pi, inf, matrix
mp.dps = 30
def std_tilt(weights, n, s):
    # weights[k] for k index array ks; distribution ∝ weights * exp(-2 s k/n)
    ks, w = weights
    # use log-sum-exp in mpmath
    lw = [mp.log(x) - 2*s*k/n for k,x in zip(ks,w)]
    m = max(lw)
    e = [mp.e**(l-m) for l in lw]
    Z = mp.fsum(e)
    m1 = mp.fsum(ei*k for ei,k in zip(e,ks))/Z
    m2 = mp.fsum(ei*(k-m1)**2 for ei,k in zip(e,ks))/Z
    return sqrt(m2)/n
def EN(n):
    W1 = (list(range(1,n+1)), [mpf(k)**2 for k in range(1,n+1)])
    W2 = (list(range(0,n)), [mpf(n-j)**2 for j in range(0,n)])
    f = lambda s: std_tilt(W1,n,s)+std_tilt(W2,n,s)
    pts = [0,1,4,16,64]+[n*x for x in (1,4,16,64)]+[inf]
    pts = sorted(set(pts), key=lambda x: float(x))
    return 2/pi*quad(f, pts)
for n in (25,50,100,200,400):
    v = EN(n)
    print(n, v, v - (1+sqrt(3))/pi*log(n))
