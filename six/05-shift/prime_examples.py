"""Explicit instances with linear forms and rigorous primality checks."""
from regular import *
from certify import pair
from flint import fmpz
def test(A,B,h,k,L,t):
    p,q,r,s=[m*t+v for m,v in L]
    if not all(x>1 and fmpz(x).is_prime() for x in [p,q,r,s]):return False
    n,x=pair(A,p,q)
    N,y=pair(B,r,s)
    assert y==k*x and N==n+h
    print('h k A B t n digits',h,k,A,B,t,n,len(str(n)))
    print('forms',L, 'p q r s',p,q,r,s)
    return True
if __name__=='__main__':
    if not __debug__:raise ValueError('Do not disable assertions')
    A,B,h,k=2,8910720,2,3
    for c in range(2,1000):
        try:L=forms(A,B,h,c)
        except ValueError:continue
        if admissible(L) and test(A,B,h,k,L,24799):
            print('c',c)
    for h,k in [(7,1),(21,1),(2,3),(16,3),(64,3)]:
        x=next(((A,B) for A,B,K in corpus() if K==k and compatible(A,B,h)),None)
        if x is None:continue
        A,B=x
        for c in range(2,200):
            try:L=forms(A,B,h,c)
            except ValueError:continue
            if admissible(L):break
        else:
            L=forms(A,B,h)
        tests(A,B,h,L)
        for t in range(1,10000001):
            if test(A,B,h,k,L,t):break
        else:raise RuntimeError((A,B,h,k))
