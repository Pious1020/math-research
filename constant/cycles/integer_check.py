"""Independent proof of the first 120 decimals, using only integer operations.

Endpoints below are integers in units of 1/D. Every // is a floor even
on negative inputs. No logarithm, float, zeta or special function is called.
"""
from math import comb, factorial
from pathlib import Path
import re

A = 64
K = 120
J = 820
D = 2**(J+1)


def ceil(x, y):
    assert y>0
    return -((-x)//y)


def mul(lo, hi, x, y):
    assert lo<=hi and 0<=x<=y
    return min(lo*x,lo*y)//D, ceil(max(hi*x,hi*y),D)


def small():
    # Product of f(1/m) over positive odd m <= A together with twice
    # the sum of 1/m.  The exponential will be applied only at the end.
    lo = hi = D
    a = 0
    for m in range(1,A+1,2):
        a += (2*D)//m
        val = D
        for k in range(1,K+1):
            val += (D<<k)//((2**k-1)*factorial(k)*m**k)
        extra = K + ceil(4*D,factorial(K+1))
        lo,hi=mul(lo,hi,val,val+extra)
    return lo,hi,a,a+A//2


def log_series():
    # Direct formal log(1+B) = B - B^2/2 + ..., B(y)=f(y/4)-1.
    # All coefficients of B and its powers are nonnegative.
    b = [0]+[D//(2**k*(2**k-1)*factorial(k)) for k in range(1,K+1)]
    lo = [0]*(K+1)
    hi = lo[:]
    p=q=[D]+[0]*K
    for j in range(1,K+1):
        u,v=[0]*(K+1),[0]*(K+1)
        for k in range(j,K+1):
            u[k]=sum(p[k-i]*b[i] for i in range(1,k-j+2))//D
            v[k]=ceil(sum(q[k-i]*(b[i]+1) for i in range(1,k-j+2)), D)
            x,y=(u[k],v[k]) if j%2 else (-v[k],-u[k])
            lo[k] += x//j
            hi[k] += ceil(y,j)
        p,q=u,v
    return lo,hi


def eta_weights():
    # The coefficient c_i is sum_{j=i}^J binom(j,i) 2^(J-j).
    weights = []
    tail=D
    for i in range(J+1):
        tail-=comb(J+1,i)
        weights.append(tail if i%2==0 else -tail)
    assert weights[0]==D-1 and abs(weights[-1])==1
    return weights


def log_tail():
    c = eta_weights()
    lo,hi = log_series()
    scale = 4
    # Sum of abs coefficients of log f(y/4) <= log(3)<2.
    bound = ceil(2*D*scale**(K+1)*A, K*(A-scale)*A**K)
    low,high = -bound,bound
    for k in range(2,K+1):
        # D*eta(k) is in [t,t+J+2] by the Euler transform.
        t = sum(w//(i+1)**k for i,w in enumerate(c))
        num,den = scale**k*(2**k-1), 2**k-2
        cut = sum((D*scale**k)//m**k for m in range(1,A+1,2))
        x = t*num//den-cut-A//2
        y = ceil((t+J+2)*num,den)-cut
        a,b=mul(lo[k],hi[k],max(x,0),y)
        low+=a
        high+=b
    return low,high


def exponential(a,b):
    assert 0<a<=b<=10*D
    x=y=lo=hi=D
    for j in range(1,301):
        x=(x*a)//(D*j)
        y=ceil(y*b,D*j)
        lo+=x
        hi+=y
    return lo,hi+ceil(2*D*10**301,factorial(301))


def compute():
    x,y,a,b=small()
    s,t=log_tail()
    l,u=exponential(a-t,b-s)
    # C = product_{m<=A} f(1/m) / exp(2 sum_{m<=A} 1/m - log_tail)
    return (x*D)//u,ceil(y*D,l)


if __name__=="__main__":
    x,y=compute()
    assert 0<x<y<D
    print("Enclosure in integer units of 2^(-821)")
    print("lower =",x)
    print("upper =",y)
    places=120
    prefix=x*10**places//D
    assert prefix*D<x*10**places and y*10**places<(prefix+1)*D
    print(f"{prefix} < 10^{places} C < {prefix+1}")
    path=Path(__file__).with_name("certify.log")
    if path.exists():
        assert str(prefix)==re.search(r'\n(\d+) < 10\^120 C',path.read_text())[1]
        print("All 120 digits agree with the independent ball calculation.")
