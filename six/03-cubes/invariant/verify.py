"""Exact finite proof for unit-invariant sets. Run with Python 3.10 or later.

Only cubes.txt is needed. No MILP software, floating-point arithmetic or
files from the discovery process are used.
"""
from itertools import product
from math import lcm
from pathlib import Path
from functools import cache


def require(test, msg):
    if not test:
        raise ValueError(msg)


def exact_power(n,p):
    require(n!=0,'undetermined valuation')
    d=1
    while n%p==0:
        d*=p
        n//=p
    return d


def smooth(n):
    return exact_power(n,2)*exact_power(n,3)*exact_power(n,5)


def check_anchor():
    """An arbitrary j>=4 is represented by 4 in the two-adic column."""
    total=0
    for k,r,s in product((1,21),range(4),range(3)):
        if r==s==0:continue
        # v is normalized to have local components 2, 3^r, 5^s.
        # k is the ODD-prime residue of K. K is 1 modulo 2^(j+1).
        x3=26 if r else (23 if k==1 else 24)
        x5=24 if s else (18 if k==1 else 13)
        for a,b,c in product(range(4),range(3),range(2)):
            if a+b+c==0:continue
            i=a-b-c
            if not i:
                # Balanced terms are v, 2v, 3v or units times v, 2v, 6v.
                m=b+c+2*c*(k-1)
                require(smooth(m) in ({1,2,3} if k==1 else {1,2,6}),'balanced sum')
            else:
                d=b+c+2*c*(k-1)
                e2=exact_power(-5*i+2*(b+c),2)
                e3=exact_power(i*x3+d*3**r,3)
                e5=exact_power(i*x5+d*5**s,5)
                require(e3<27 and e5<25 and e2<=16,'insufficient precision')
                require(e2*e3*e5 in {1,2,3,5,6,8,9,16},'mixed sum')
                if e2==16:require((a,b+c)==(1,3),'wrong symbolic layer')
            total+=1
    print(total,'local anchor checks')


def read_constraints():
    constraints={frozenset(d*j for j in range(1,6))
                 for d in [1,2,3,4,5,6,8,9,10,12,15,16,18,24,25,27,30,32,36,45,48,50,54]}
    records=Path(__file__).with_name('cubes.txt').read_text().splitlines()
    for line in records:
        t=tuple(map(int,line.split()))
        require(len(t)==6 and min(t)>0,'invalid cube')
        C=frozenset(smooth(sum(t[j] for j in range(6) if mask&(1<<j)))
                    for mask in range(1,64))
        constraints.add(C)
    print(len(records),'six-tuples and 23 diagonals give',len(constraints),'constraints')
    return sorted(constraints,key=lambda c:(max(c),len(c),sorted(c)))


def main():
    check_anchor()
    C=read_constraints()
    D=set().union(*C)
    L=lcm(8,48,20,72,64,*D)
    # All weights are in units of 1/L.
    weight={d:L//d for d in D}
    threshold=5*L//8
    requirement=(5*L//48,L//20,5*L//72,5*L//64,L//8)
    hits={d:sum(1<<i for i,c in enumerate(C) if d in c) for d in D}
    counts=[0,0]
    @cache
    def feasible(mask,credit,req):
        # req contains remaining lower bounds for the five sums. The first
        # three are mandatory and at least one of the other two is required.
        if credit<=max(req[0],req[1],req[2],min(req[3],req[4])):
            counts[1]+=1
            return False
        if mask==0:
            return True
        counts[0]+=1
        clause=C[(mask&-mask).bit_length()-1]
        for d in clause:
            w=weight[d]
            if w>=credit:continue
            categories=(d%6!=0,d%5!=0,d%3!=0,d%4!=0,d>=8 and (d&(d-1))==0)
            new_req=tuple(max(0,a-w) if active else a for a,active in zip(req,categories))
            if feasible(mask & ~hits[d],credit-w,new_req):
                return True
        return False
    require(not feasible((1<<len(C))-1,threshold,requirement),'insufficient constraints')
    print('common denominator',L,'strict budget',threshold)
    print('distinct branching states',counts[0],'cached terminal prunings',counts[1])
    print('No feasible hitting set below normalized cost 5/8. PASS')


if __name__=='__main__':
    main()

