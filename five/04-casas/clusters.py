"""Necessary conditions at primes 2 and 3. All residual witnesses are 0 or 1."""
from scenarios import allcases, pat, name, count, Counter
from itertools import product
from math import comb
def residue_tuples(p):
    # Translate the witness y_j to 0 and y_{12-j} to 1.
    j={2:8,3:9}[p]
    for vec in product((0,1),repeat=11):
        y=(0,)+vec
        if y[j] or not y[12-j]:continue
        # P(1)/p mod p after substituting a_j=a_12=0 and
        # a_{12-j}=-sum binom(12-j,i) a_i
        c=[comb(12,i) for i in range(12)]
        for i in range(12-j):c[i]-=c[12-j]*comb(12-j,i)
        c[j]=c[12-j]=0
        assert all(e%p==0 for e in c)
        a=[1]
        for i in range(1,12):
            a.append(-sum(comb(i,h)*v*y[i]**(i-h) for h,v in enumerate(a))%p)
        if sum(e*v for e,v in zip(c,a))%(p*p)==0:yield y
def components(p):
    # Precompute the equality constraints on indices as bitsets.
    return [sum(y[i]<<i for i in range(1,12)) for y in residue_tuples(p)]
filters={p:components(p) for p in [2,3]}
def mask(w):
    z=[0]*(max(w)+1)
    for i,j in enumerate(w[1:]+(0,),1):z[j]|=1<<i
    return z
def feasible(m,w,p):
    d=12-max(i for i in range(1,11) if w[i])
    for b in filters[p]:
        if any((e&b) not in (0,e) for e in m):continue
        # distinct labels give distinct roots and 0 is at least d-fold
        zero_side=sum(bool(e&b) for e in m)+(d-1)*bool(b&m[0])
        if zero_side>12-{2:8,3:9}[p] or len(m)+d-1-zero_side>{2:8,3:9}[p]:continue
        return True
    return False
def compatible(w):
    z=mask(w)
    return all(feasible(z,w,p) for p in [2,3])
def candidates(lo=0,hi=7):
    for w in allcases(lo,hi):
        if compatible(w):yield w
if __name__=='__main__':
    print({p:len(v) for p,v in filters.items()})
    cc=Counter()
    for w in candidates():cc[pat(w),count(w)]+=1
    for s in sorted(set(s for s,n in cc)):
        print(s,[cc[s,i] for i in range(8)])
    print(sum(cc.values()),[sum(v for (s,r),v in cc.items() if r==i) for i in range(8)])
    data={t:int(n) for f in ('first.log','first56.log') for t,n,_ in map(str.split,open(f))}
    print(Counter((pat(w),count(w)) for w in candidates(5) if data.get(name(w),-1)))
    print([(name(w),data.get(name(w))) for w in candidates(6) if data.get(name(w),-1)])
