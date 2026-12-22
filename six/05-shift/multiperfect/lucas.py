"""A small standard-library primality verifier using factors of N+1.

Computations take place in (Z/N)[X]/(X^2-PX-1). An element is (a,b)=a+bX.
See proof.md for the argument that these checks suffice.
"""
from math import gcd, prod, isqrt


def power(x, k, P, N):
    a,b=x
    u,v=1,0
    for c in bin(k)[2:]:
        v2=v*v
        u,v=(u*u+v2)%N,(2*u*v+P*v2)%N
        if c=='1':
            if (a,b)==(0,1):
                u,v=v,(u+P*v)%N
            else:
                u,v=(u*a+v*b)%N,(u*b+v*a+P*v*b)%N
    return u,v


def check_large(N, factors, P):
    """Requires the prime powers in factors to have been verified separately."""
    if N<3 or N%2==0 or P<1 or gcd(N,P*P+4)!=1:
        return False
    K=1
    qs=[]
    for q,e in sorted(factors.items(),key=lambda t:-(t[0]**t[1])):
        K*=q**e
        qs.append(q)
        if (K-1)**2>N:break
    if (K-1)**2<=N or (N+1)%K:return False
    # Compute X^((N+1)/q) for each q via a product tree.
    def visit(x,S):
        if len(S)==1:
            return gcd(x[1],N)==1 and power(x,S[0],P,N)[1]==0
        mid=len(S)//2
        L,R=S[:mid],S[mid:]
        return (visit(power(x,prod(R),P,N),L) and
                visit(power(x,prod(L),P,N),R))
    return visit(power((0,1),(N+1)//prod(qs),P,N),qs)


def check_small(p, table, proved):
    if p in proved:return
    if p<10000:
        if p<2 or any(p%d==0 for d in range(2,isqrt(p)+1)):
            raise ValueError(('composite',p))
    else:
        a,f=table[str(p)]
        if prod(q**e for q,e in f)!=p-1 or pow(a,p-1,p)!=1:
            raise ValueError(('factorization',p))
        for q,e in f:
            if q>=p or q<2 or e<=0:raise ValueError(('factor',p,q,e))
            check_small(q,table,proved)
            if gcd(pow(a,(p-1)//q,p)-1,p)!=1:
                raise ValueError(('order',p))
    proved.add(p)

