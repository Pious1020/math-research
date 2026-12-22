"""Exact augmented Jacobian obstruction over the residue field."""
from weighted import *
from math import prod
def norm(f,num=1):
    v=min(valuation(c)+num*sum(e) for e,c in f.items())
    return {e:(c*11**(num*sum(e)))//(11**v) for e,c in f.items()}
def evalat(f,x):
    return sum(c*prod(b**j for b,j in zip(x,e)) for e,c in f.items())
def deriv(f,i):
    return {e[:i]+(e[i]-1,)+e[i+1:]:c*e[i] for e,c in f.items() if e[i]}
def augmented(w,x):
    G=[norm(f) for f in rems(w,False)]
    assert all(evalat(f,x)%11==0 for f in G)
    return [[evalat(deriv(f,i),x)%11 for i in range(len(x))]+[evalat(f,x)//11%11] for f in G]
def det(A):
    if not A:return 1
    return sum((-1)**i*b*det([x[:i]+x[i+1:] for x in A[1:]]) for i,b in enumerate(A[0]) if b)
if __name__=='__main__':
    for t in ['211130456','211133456']:
        w=parse(t);x=[6,0,9,6,1]
        mat=augmented(w,x)
        print(t,x,mat,'det mod 11',det(mat)%11)
