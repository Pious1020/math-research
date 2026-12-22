"""Verify the witness polynomials for every middle k up to n=25, exactly."""
from itertools import combinations
from math import comb
import sympy as sp
from certify import lap,x

def check(n,k):
    j=k-2
    def edge(a,b):
        if a==0: return b!=3
        if a==1: return b!=2
        return 4<=a<b<5+j
    g=sum(1<<i for i,(a,b) in enumerate(combinations(range(n),2)) if edge(a,b))
    m=g.bit_count()
    assert m==comb(j+1,2)+2*n-5
    assert m+comb(k+1,2)==n+(n-2)+2*j+j*(j+1)
    L=lap(n,hex(g))
    target=x*(x*x-n*x+n-2)*(x*x-n*x+n)*(x-2)**(n-5-j)*(x-j-3)**j
    assert tuple(L.charpoly(x).all_coeffs())==tuple(sp.Poly(target,x).all_coeffs())
    return hex(g)
if __name__=='__main__':
    for n in range(5,26):
        cases=[check(n,k) for k in range(2,n-2)]
        print(n,len(cases),'OK',cases[0],cases[-1])
