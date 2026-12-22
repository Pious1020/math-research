from mpmath import mp, mpf, quad, sqrt, exp, sinh, cosh, log, pi, inf, factorial, gammainc
mp.dps = 60

def Ij(j, s):
    # int_0^1 v^j e^{-2 s v} dv, stable: j!/a^{j+1} * P(j+1,a)
    a = 2*s
    if a == 0:
        return mpf(1)/(j+1)
    return gammainc(j+1, 0, a, regularized=True)*factorial(j)/a**(j+1)

def var_cont(w, s):
    # w: dict power->coeff
    M = [sum(c*Ij(j+k, s) for j,c in w.items()) for k in range(3)]
    return M[2]/M[0] - (M[1]/M[0])**2

def sig(w,s): return sqrt(var_cont(w,s))

def A1(w, c):
    f1 = quad(lambda s: sig(w,s), [0,mpf(1)/4,mpf(1)/2,1])
    f2 = quad(lambda s: sig(w,s) - c/s, [1,2,4,8,16,32,64,128,256,inf])
    return f1+f2

def std_disc(lam): return sqrt(2*cosh(2*lam)+1)/sinh(2*lam)
A2 = quad(lambda l: std_disc(l) - sqrt(3)/(2*l), [0,1]) + quad(std_disc, [1,inf])
a0 = A1({0:1}, mpf(1)/2)
a1 = A1({2:1}, sqrt(3)/2)
at1 = A1({0:1,1:-2,2:1}, mpf(1)/2)
print('A1(1)=',a0)
print('A1(v^2)=',a1); print('A1((1-v)^2)=',at1); print('A2=',A2)
print('kappa0=',2/pi*(2*a0+log(2)))
print('kappa1=',2/pi*(a1+at1+A2+log(2)/2))
