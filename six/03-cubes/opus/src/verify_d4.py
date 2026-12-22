# Exact check of the d=4 weighting: x=(p,q) in Z_N = P x Q (Q = 3-part), p uniform on P,
# q ~ mu (3-adic layer measure).  Claim: nu(y) = sum_{j=1..3} Pr[jx=y] <= 4/N for all y in Z_N.
from fractions import Fraction as F
def v3(x,N):
    if x%N==0: return None
    k=0
    while x%3==0: x//=3; k+=1
    return k
def check(N):
    pass
    b=0; Q=1
    while N%(3*Q)==0: Q*=3; b+=1
    P=N//Q
    # mu on Z_Q via layers
    c=(b+1)//2
    def m(q):
        q%=Q
        if q==0: return F(1,9**c)
        k=v3(q,Q)
        return F(4,3**(b+1)) if k%2==0 else F(0)
    tot=sum(m(q) for q in range(Q)); assert tot==1, tot
    # distribution of x in Z_N via CRT: x = unique element with x mod P = p, x mod Q = q
    from itertools import product
    crt={}
    for x in range(N): crt[(x%P,x%Q)]=x
    w=[F(0)]*N
    for x in range(N):
        wx=F(1,P)*m(x%Q)
        if wx==0: continue
        for j in (1,2,3): w[(j*x)%N]+=wx
    mx=max(w); return mx<=F(4,N), mx*N
for N in list(range(1,121))+[162,216,243,324,360,486,540,729,972]:
    ok,val=check(N); print(N, ok, "max nu * N =", val)
