"""Direct finite gap criterion for H where the coarser square bound fails."""
from math import gcd,isqrt
import json
from itertools import combinations
def isprime(n):return n>=2 and all(n%i for i in range(2,isqrt(n)+1))
def previous(h):
    return next(p for p in range(2*h-1,h,-2) if isprime(p))
def checks(t,h):
    # If u>v are relatively prime, uv divides t, and t*u/v<=H,
    # writing t=muv gives m u^2<=H, u<=sqrt(H).
    return [(u,v) for u in range(2,isqrt(h)+1) for v in range(1,u)
            if t*u<=h*v and t%(u*v)==0 and gcd(u,v)==1]
def hard(h,p):
    return [(a,checks(a,h),checks(p-a,h)) for a in range(p-h,p//2+1)
            if checks(a,h) or checks(p-a,h)]
if __name__=='__main__':
    for h in range(16,1300):
        p=previous(h);g=2*h-p
        if g>=isqrt(h):
            print(h,p,g,hard(h,p),(p-h)**2*2>h*h)
