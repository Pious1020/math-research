"""Integer check of the local-lemma sums for m=26..511. See large.md.

All roundings are upwards. A value in this file is in units of 1/SCALE.
"""
from math import comb, factorial, isqrt, prod
from functools import cache
from collections import Counter

SCALE=10**15


def ceil(a,b):
    return -((-a)//b)


@cache
def f(n):
    return factorial(n)


@cache
def sq3(n):
    """Ceiling of 3^(n/2)."""
    x=3**max(0,n)
    return 1+isqrt(x-1)


def partitions(n,limit):
    if n==0:
        yield ()
    else:
        for x in range(1,min(limit,n)+1):
            for rest in partitions(n-x,x):
                yield (x,)+rest


def small(m,s):
    t=m+2
    V=m*comb(m,2)
    total=0
    for b in partitions(t-s,m):
        g=len(b)
        k=t-s-g
        if g<2 or g>m or k<=1: continue
        count=Counter(b)
        orderings=f(g)//prod(f(i) for i in count.values())
        choices=comb(m,g)*orderings*prod(comb(m,j) for j in b if j>1)
        P=sum(comb(j,2) for j in b)
        label=(f(t)//f(t-k))*(g+s)*sq3(g+s-2)
        h=count[2]
        if h:
            tail=f(t-2*h)//f(t-2*h-(k-h))
            D=(2-s)**h*tail
            label=min(label,D*(f(2*k+h)//f(2*k))*sq3(g+s-h-1))
            label=min(label,D*comb(t-h,h)*(g+s)*sq3(g+s-2))
        inside=f(t)//prod(f(j) for j in b)*prod(j*sq3(j-2) for j in b)
        label=min(label,inside)
        if s:
            # The whole tournament at the extension point is fixed.
            label=min(label,t*sq3(t-2))
        num=SCALE*(1+s)*choices*label*P*5**(P-1)
        den=V<<((g-1)*P+2*(P-1))
        total+=ceil(num,den)
    return total


def coarse(m,s):
    t=m+2
    n=t-s
    V=m*comb(m,2)
    total=0
    for g in range(2,min(m,n-2)+1):
        k=n-g
        a,r=divmod(n,g)
        P=g*comb(a,2)+r*a
        assert P>=2
        # Sum of position choices, with rows already specified.
        selections=min(comb(n-1,k)*comb(m,2)**k,comb(m*g,n))
        label=(f(t)//f(t-k))*(g+s)*sq3(g+s-2)
        num=SCALE*(1+s)*comb(m,g)*selections*label*P
        # (5/4)^(P-1) <= 2^ceil((P-1)/3).
        den=V<<((g-1)*P-ceil(P-1,3))
        total+=ceil(num,den)
    return total


def profile(m):
    one=ceil(SCALE*6*sq3(m-1),2**(m-1))
    other=sum((small if m<40 else coarse)(m,s) for s in (0,1))
    a=one+other
    # New-point extension using the union bound. Strict slack also
    # allows any family of size at most the tabulated number.
    t=m+2
    size=(SCALE//5-1)//a
    assert size>=1
    assert (size+1)**128>2**(m-26)
    assert 4*t*size*(m*m+1)**(m+1)<2**comb(m+1,2)
    return one,other,a,size


if __name__=='__main__':
    worst=0
    for m in range(26,512):
        one,other,a,size=profile(m)
        worst=max(worst,a)
        if m<=42 or m in (48,64,128,256,511):
            print("m",m,"charge units",one,other,"sum",a,"family bound",size,flush=True)
    assert worst<SCALE//5
    print("Worst upper bound",worst,"/",SCALE)
    print("Every m = 26 through 511 passed.")
