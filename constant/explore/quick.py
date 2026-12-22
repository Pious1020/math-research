# Exploratory (non-rigorous) evaluation of the critical-point constant.
from mpmath import mp, mpf, quad, sqrt, exp, sinh, cosh, log, pi, inf, expm1
mp.dps = 30

def moments_cont(w_coeffs, s):
    # w(v)= sum c_j v^j on [0,1]; M_k = int_0^1 v^k w(v) e^{-2 s v} dv
    def M(k):
        return sum(c*quad(lambda v: v**(j+k)*exp(-2*s*v), [0,1]) for j,c in enumerate(w_coeffs))
    return M(0), M(1), M(2)

def sigma_cont(w, s):
    m0,m1,m2 = moments_cont(w, s)
    var = m2/m0 - (m1/m0)**2
    return sqrt(var)

def A1(w, c):
    f1 = quad(lambda s: sigma_cont(w,s), [0,1])
    f2 = quad(lambda s: sigma_cont(w,s) - c/s, [1,4,16,64,inf])
    return f1+f2

def std_disc(lam):  # weights k^2, k>=1
    return sqrt(2*cosh(2*lam)+1)/sinh(2*lam)

A2 = quad(lambda l: std_disc(l) - sqrt(3)/(2*l), [0,1]) + quad(std_disc, [1,inf])
a1 = A1([0,0,1], sqrt(3)/2)
at1 = A1([1,-2,1], mpf(1)/2)
a0 = A1([1], mpf(1)/2)
k0 = 2/pi*(2*a0 + log(2))
k1 = 2/pi*(a1 + at1 + A2 + log(2)/2)
print('A1(v^2)=',a1); print('A1((1-v)^2)=',at1); print('A2=',A2)
print('kappa0 (Wilkins check 0.6257358072)=',k0)
print('kappa1=',k1)
