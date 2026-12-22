"""Integral witness equations, valuation scales and initial forms for degree 12."""
from collections import defaultdict
from math import comb
from fractions import Fraction
from scenarios import count,name,parse,pat
from clusters import candidates
import sys

def lin(parts):
    # In each summand multiply a sparse polynomial by c times a power of a single coordinate.
    ans=defaultdict(int)
    for c,F,k,d in parts:
        if not c or (k==0 and d):continue
        if k<2 or d==0:
            for e,a in F.items():ans[e]+=c*a
        else:
            for e,a in F.items():ans[e[:k-2]+(e[k-2]+d,)+e[k-1:]]+=c*a
    return {e:a for e,a in ans.items() if a}
def data(w):
    a=[{(0,)*count(w):1}]
    for i in range(1,11):
        a.append(lin((-comb(i,j),f,w[i],i-j) for j,f in enumerate(a)))
    d=12-max(i for i in range(1,11) if w[i])
    F=[lin([(comb(12,i),a[i],1,0)]) for i in range(13-d)]
    return F,d
def rems(w,center=True,order=None):
    F,d=data(w)
    equations=[]
    if order is None:order=range(2,max(w)+1)
    for j in [1,*order]:
        q=[F[0]]
        for f in F[1:]:
            q.append(lin([(1,q[-1],j,1),(1,f,1,0)]))
        equations.append(q.pop())
        if j!=1 or center:F=q
    return equations
def valuation(c,p=11):
    assert c
    e=0
    while c%p==0:
        e+=1;c//=p
    return e
def scale(w):
    F,d=data(w)
    # -12*T^11 has valuation 11*lambda at a root of least positive valuation.
    return min(Fraction(valuation(c),i-1-sum(e))
               for i,f in enumerate(F) for e,c in f.items() if i>1+sum(e))
def monom(e):
    return ''.join(f'*x{i}' if a==1 else f'*x{i}^{a}' for i,a in enumerate(e,2) if a)
def expand(f,sl,prec=1,p=11):
    if not f:return '0'
    N=sl.denominator;u=sl.numerator
    v={e:valuation(c,p) for e,c in f.items()}
    wt={e:u*sum(e)+N*v[e] for e in f}
    base=min(wt.values())
    terms=[]
    for e,c in f.items():
        k=wt[e]-base
        if k>=prec:continue
        C=c//(p**v[e])%p
        assert C and prec<=N
        terms.append(str(C)+monom(e)+(f'*t^{k}' if k else ''))
    return '+'.join(terms)
def weight_code(w,ext=0,center=True,ordertype='dp'):
    sl=scale(w)
    N=sl.denominator
    prec=1 if ext==0 else min(ext,N)
    x=[f'x{i}' for i in range(2,max(w)+1)]
    eq=[expand(f,sl,prec) for f in rems(w,center=center)]
    if prec>1:
        x.append('t')
        eq.append('t^'+str(prec))
    v='vdim(J)' if prec==1 else 'int(reduce(t^'+str(prec-1)+',J)!=0)'
    return (f'ring R=11,({",".join(x)}),{ordertype};\nideal I='+','.join(eq)+
            ';\nideal J=std(I); print("'+name(w)+' "+string('+v+')+" "+string(size(J))); kill R;\n')
def firstsurvivors():
    data={t:int(n) for t,n,_ in map(str.split,open('compatible.log'))}
    for w in candidates():
        if data.get(name(w),-1):yield w
if __name__=='__main__':
    print('option(redSB);')
    prec=int(sys.argv[1])
    for w in (map(parse,sys.argv[2:]) if len(sys.argv)>2 else firstsurvivors()):
        print(weight_code(w,prec))
    print('quit;')
