#!/usr/bin/env python3
"""Produce min(3, #3-good partitions) distinct witnesses.

Every symbolic small template is checked coefficient by coefficient. The general
existence recursion is in opus/code/construct.py. Only Python's stdlib is needed.
"""
import argparse,itertools as it,json,sys
from pathlib import Path
from functools import lru_cache
from random import Random
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'opus/code'))
from construct import good,H,level,balanced_interval,shift,sigma_delta,is_pow3

if not __debug__:raise SystemExit('Run without -O')
def canonical(A):return tuple(sorted(tuple(sorted(b)) for b in A))
def check(parts,expected,allowed):
    assert sorted(x for b in parts for x in b)==sorted(expected)
    assert all(1<=len(b)<=3 and allowed(b) for b in parts)
def check3(sols,expected,allowed):
    assert len(sols)==len({canonical(p) for p in sols})==3
    for p in sols:check(p,expected,allowed)

def exact_cover(S,f):
    S=set(S)
    B={x:[] for x in S}
    for r in (1,2,3):
        for z in it.combinations(sorted(S),r):
            if f(z):
                for x in z:B[x].append(z)
    def rec(R):
        if not R:
            yield []
            return
        x=min(R,key=lambda x:(sum(R.issuperset(b) for b in B[x]),x))
        for b in B[x]:
            if R.issuperset(b):
                for p in rec(R.difference(b)):yield [b]+p
    yield from rec(S)

def powpart(b):return is_pow3(sum(b))
@lru_cache(None)
def small(n):
    return list(exact_cover(range(1,n+1),powpart))

# A term (u,v,w) means u + v*R + w*P, where R,P are powers of three.
def admissible(b):
    u,v,w=map(sum,zip(*b))
    return ((v,w)==(0,0) and is_pow3(u)) or (u==0 and (v,w) in [(1,0),(3,0),(0,1)])
low={4:5,6:6,7:7}
near={-6:7,-4:5,-3:3,-2:3,-1:2,0:3,1:3,2:4,3:6,5:7}
short={4:6,6:7,7:9,8:9,9:10,10:12,11:12,12:16,13:14,14:16}
def template_set(kind,j):
    c={'low':low,'near':near,'short':short}[kind][j]
    S=[(i,0,0) for i in range(1,c+1)]
    if kind=='low': S+=[(i,1,0) for i in range(-c,j+1)]
    elif kind=='near':
        S+=[(i,1,0) for i in range(-c,c+1)]
        S+=[(i,-1,1) for i in range(-c,-j)]
    else: S+=[(i,0,1) for i in range(-c,-j)]
    return S
@lru_cache(None)
def templates(kind,j):
    S=template_set(kind,j)
    sols=list(it.islice(exact_cover(S,admissible),3))
    check3(sols,S,admissible)
    return sols
def pairs(m,s): # all x at least m in complementary pairs
    return [(i,s-i) for i in range(m,(s+1)//2)]
def apply_template(kind,j,R,P):
    c={'low':low,'near':near,'short':short}[kind][j]
    E=[]
    if kind!='short': E+=pairs(c+1,R)
    if kind!='low': E+=pairs(c+1+(R if kind=='near' else 0),P)
    return [E+[tuple(u+v*R+w*P for u,v,w in b) for b in sol] for sol in templates(kind,j)]

def three_balanced(ell):
    """Three zero-sum partitions whenever ell=3k or 3k+1, k>=3."""
    k,j=divmod(ell,3); assert j!=2 and k>=3
    P=balanced_interval(ell)
    r,t=divmod(k,3)
    if t==0:
        sel=[1,2*r+1,4*r+1]
        new=[(-6*r,-r,7*r),(-5*r,-4*r,9*r),(-3*r,-2*r,5*r)]
    elif t==1:
        sel=[0,2*r+3,4*r+2]
        new=[(-9*r-3,2*r+2,7*r+1),(-7*r-2,-2*r,9*r+2),(-5*r-1,1,5*r)]
    elif k==5:
        sel=[0,5,6,9]
        new=[(-15,7,8),(-12,1,11),(-8,-6,14),(-3,-1,4)]
    else:
        sel=[2*r,4*r+5,6*r+3]
        new=[(-8*r-6,3*r+4,5*r+2),(-4*r-2,-3*r-3,7*r+5),(-r,-1,r+1)]
    return [P,[tuple(-x for x in b) for b in P],
            [b for i,b in enumerate(P) if i not in sel]+new]

def balanced_parts(S):
    yield from exact_cover(S,lambda b: (len(b)==3 and sum(b)==0) or b==(0,))
def pairings(S):
    if not S:yield [];return
    z=min(S)
    for y in sorted(S-{z}):
        for p in pairings(S-{z,y}):yield [(z,y)]+p
@lru_cache(None)
def three_sigma(N):
    """Only four values are needed. Keep the exact noncollision condition."""
    assert N in (4,7,10,13)
    P=9 if N==4 else 27
    Q,_=sigma_delta(N)
    ans=[]
    for l in range(4):
        for old in it.combinations(Q,l):
            for add in pairings(set(sum(old,()))):
                q=sorted(set(Q).difference(old).union(add))
                F={z+s-2*N-1 for z,s in q}|{2*N-2}
                if len(F)!=N or any(P-x in F for x in F): continue
                for b in balanced_parts(F):
                    if any(q==a[0] for a in ans):continue
                    assert sorted(sum(q,()))==list(range(1,2*N-1))
                    assert max(map(abs,F))<=2*N-2
                    check(b,F,lambda z:len(z) in (1,3) and sum(z)==0)
                    ans.append((q,b))
                    if len(ans)==3:return ans
    raise AssertionError(N)
def hard(T,j):
    P=3*level(j)[1]
    if 2*j+1<=P:
        D=set(range(1,j-1))|{2*j-1}
        F=H(j)+([(P-2*j+1,2*j-1)] if 3*j<T else [])
        options=[(D,F,shift(p,T)) for p in three_balanced(j-2)]
    else:
        N=j-(P-1)//2; e=P-1-j
        q,delta=sigma_delta(N)
        if e>=9:
            choices=[(q,delta,parts) for parts in three_balanced(e)]
        elif N in (4,7,10,13):
            choices=[(Q,b,balanced_interval(e)) for Q,b in three_sigma(N)]
        else:
            assert P>=81 and N>=34
            a=2 if N%2==0 else 3
            choices=[(q,delta[:a-1]+[tuple(2*x for x in B) for B in p],balanced_interval(e))
                     for p in three_balanced(N//2-a)]
        options=[]
        for Q,b,central in choices:
            F=good(e)+shift(b,P)
            D=set(x for block in F for x in block)
            assert all(T-x not in D for x in D)
            A=shift(central,T)+[(T+e+z,T+e+s,T-2*e-z-s) for z,s in Q]
            options.append((D,F,A))
    W=[(T+j-1,T+j,T-2*j+1)]
    return [W+F+A+[(x,y) for x,y in pairs(1,T) if x not in D and y not in D] for D,F,A in options]

def small_count(n):
    if n<27:return min(3,len(small(n)))
    T=level(n)[1]
    j=n-T
    if j in (0,1,2,3,5) or n in (3*T-1,3*T-2,3*T-4):return 1
    if n in (3*T-3,3*T-6):return 2
    return 3

def produce(n):
    if n<27:return small(n)[:3]
    T=level(n)[1]; j=n-T;P=3*T
    if 2*n<P:
        if j in (0,1,2,3,5):return [good(n)]
        if j in low:return apply_template('low',j,T,P)
        if j%3==2:return hard(T,j)
        F=good(T-j-1)
        return [F+shift(b,T) for b in three_balanced(j)]
    a=P-n-1
    if a in (0,1,3):return [good(n)]
    if a==2:return [[(1,2)]+pairs(3,P),[(1,2,P-3),(3,)]+pairs(4,P)]
    if a==5:
        b=[(1,2),(3,)]
        return [b+[(4,5)]+pairs(6,P),b+[(4,5,P-9),(9,)]+[p for p in pairs(6,P) if p[0]!=9]]
    if a in short:return apply_template('short',a,0,P)
    if small_count(a)>=3:
        E=pairs(a+1,P)
        return [p+E for p in produce(a)]
    R=level(a+6)[1]
    assert a-R in near and 27<=R<=T
    return apply_template('near',a-R,R,P)
def certify():
    data={'small_counts':[len(small(n)) for n in range(27)],'templates':{},
          'involutions':{str(N):three_sigma(N) for N in (4,7,10,13)}}
    for kind,choices in [('low',low),('short',short),('near',near)]:
        data['templates'][kind]={str(j):templates(kind,j) for j in choices}
    return data
def test(n):
    out=produce(n)
    assert len(out)==len({canonical(p) for p in out})==small_count(n),(n,len(out),small_count(n))
    for p in out:check(p,range(1,n+1),powpart)
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int)
    p.add_argument('--through',type=int,default=1000)
    p.add_argument('--write',action='store_true')
    a=p.parse_args()
    if a.n is not None:
        assert a.n>=1;test(a.n);print(json.dumps(produce(a.n)));return
    data=certify()
    enc=json.dumps(data,sort_keys=True,separators=(',',':'))+'\n'
    path=here/'counts-certificate.json'
    if a.write:path.write_text(enc)
    else:assert enc==path.read_text()
    print('All exact counts at n=0..26',data['small_counts'],flush=True)
    print('Verified',sum(map(len,data['templates'].values())),'symbolic templates and 4 involution cases',flush=True)
    for k in range(3,151):
        for ell in (3*k,3*k+1):
            check3(three_balanced(ell),range(-ell,ell+1),lambda z:sum(z)==0 and len(z) in (1,3))
    for n in range(1,a.through+1):test(n)
    print('Verified all outputs through',a.through,flush=True)
    rng=Random(20261220)
    ns=set(rng.randint(1000,40000) for _ in range(50))
    for t in range(4,10):
        T=3**t
        ns.update([T+x for x in (-6,-3,3,4,5,6,7,8,11,14,20,23,26)])
        ns.update([T-1-(3**(t-1)+j) for j in near])
        ns.update([T+j for j in (3**(t-1)-1,3**(t-1)-4,3**(t-1)-7)])
    for n in sorted(ns):test(n)
    print('PASS',len(ns),'additional orders through',max(ns))
if __name__=='__main__':main()
