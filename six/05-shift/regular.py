"""Check and construct four linear forms for EVERY compatible pair of fixed cores.
Python 3.10+, stdlib. Optional input pair lists come from the independent sieve.
"""
from itertools import product
from functools import cache
from math import gcd,prod
from pathlib import Path
import csv
HERE = Path(__file__).resolve().parent
@cache
def sigma(n):
    assert n > 0
    d = 2
    s = 1
    while d*d <= n:
        if n % d == 0:
            y = 1
            while n%d == 0:
                n //= d
                y = 1+d*y
            s *= y
        d += 1 if d == 2 else 2
    return s*(1+n) if n>1 else s

def compatible(A,B,h):
    g = gcd(A,B)
    if h%g: return False
    a,b,H = A//g,B//g,h//g
    return gcd(H,a*b) == 1 and (H+a-b)%2 == 0

def forms(A,B,h,c=None):
    assert compatible(A,B,h)
    g=gcd(A,B)
    a,b,H=A//g,B//g,h//g
    if a==b:
        return ((3,3*H-1),(2,-1),(2,2*H-1),(3,-1))
    if c is None:c=6*a*b*abs(a-b)*H
    assert c>=2
    x,y=b*(a*c-1),a*(b*c-1)
    if gcd(x,y)!=1:raise ValueError('not coprime')
    D=H+a-b
    u=(pow(x,-1,y)*D)%y
    w=(x*u-D)//y
    assert x*u-y*w==D
    return ((b*c*y,b*c*u-1),(x,w-1),(y,u-1),(a*c*x,a*c*w-1))

def admissible(L):
    if len(set(L))!=4 or any(m<=0 or gcd(m,v)!=1 for m,v in L):return False
    return all(any(all((m*t+v)%p!=0 for m,v in L) for t in range(p)) for p in (2,3))
def tests(A,B,h,L):
    assert admissible(L)
    # Identities of degree <=2. Three test values prove them.
    for t in (-1,0,1):
        p,q,r,s=(m*t+v for m,v in L)
        assert B*r*s-A*p*q==h
        assert B*(r+1)*(s+1)==A*(p+1)*(q+1)
def corpus():
    S={(1,1,1)}
    location=HERE/'sonnet/out'
    for a,b,k in (map(int,x.split()) for x in (location/'pairs_A2e4_B1e9.txt').read_text().splitlines()):
        S.add((a,b,k))
    for k in range(2,6):
        for a,b in (map(int,x.split()) for x in (location/f'extra_pairs_k{k}.txt').read_text().splitlines()):
            S.add((a,b,k))
    for r in csv.DictReader((location/'table_h_k.csv').open()):
        if r['A']:
            S.add(tuple(int(r[x]) for x in ['A','B','k']))
    return sorted(S,key=lambda t:(max(t),t))
def search():
    from collections import Counter
    print('Purely algebraic and local tests.')
    pairs=0
    for a,b,h in product(range(1,51),range(1,51),range(1,65)):
        if compatible(a,b,h):
            pairs+=1
            tests(a,b,h,forms(a,b,h))
    print(pairs,'compatible triples A,B<=50 h<=64 pass.')
    C=corpus()
    passed=0
    best={}
    for A,B,k in C:
        assert A*sigma(B)==k*B*sigma(A),(A,B,k)
        g=gcd(A,B)
        for h in range(g,65,g):
            if not compatible(A,B,h): continue
            passed+=1
            if (k,h) not in best:
                L=forms(A,B,h)
                tests(A,B,h,L)
                best[k,h]=(A,B,L)
    print('cores',len(C),'applicable triples through h=64',passed)
    print('covered cells',len(best),sorted(Counter(k for k,h in best).items()))
    for k in range(1,7):
        print('k',k,'uncovered h', [h for h in range(1,65) if (k,h) not in best])
    with (HERE/'regular.csv').open('w') as fp:
        w=csv.writer(fp)
        w.writerow(['h','k','A','B','P1','P2','Q1','Q2'])
        for (k,h),(A,B,L) in sorted(best.items()):
            w.writerow([h,k,A,B,*[f'{m}*t{v:+d}' for m,v in L]])
    print('PASS')
if __name__=='__main__':
    if not __debug__:raise ValueError('Do not disable assertions')
    search()
