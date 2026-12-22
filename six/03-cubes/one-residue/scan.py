"""Exact checks on the one-residue construction and its zero-sum reductions."""
from itertools import combinations_with_replacement
from math import gcd
from collections import Counter
import sys
if not __debug__: raise RuntimeError('Assertions required')

def zero_packing_free(m):
    # Reachable pairs of sums of two DISJOINT subsequences.
    # closed[j] is the bitset of first sums when the second is nonempty
    # and has sum j. open_sums allows the empty first subsequence.
    mask=(1<<m)-1
    def rotate(S,x):
        return (S<<x&mask)|(S>>(m-x))
    def extend(a,open_sums,closed):
        if len(a)>m:
            yield a
            return
        for x in range(a[-1] if a else 1,m):
            # If two disjoint zero-sums first appear when adjoining x,
            # exchange their roles so x lies in the first.
            if rotate(closed[0],x)&1:continue
            fresh=[closed[j]|rotate(closed[j],x)|closed[j-x]|
                   (open_sums if j==x else 0) for j in range(m)]
            yield from extend(a+(x,),open_sums|rotate(open_sums,x),fresh)
    yield from extend((),1,[0]*m)

def sub(m,a):
    out={0}
    for x in a:out|={(s+x)%m for s in out}
    return out

def check_projections(m):
    n=0
    units=[r for r in range(1,m) if gcd(m,r)==1]
    seen=set()
    for a in zero_packing_free(m):
        n+=1
        if a in seen:continue
        orbit={tuple(sorted(x*r%m for x in a)) for r in units}
        seen.update(orbit)
        assert set(range(m))==sub(m,a)
        for i in range(m+1):
            for j in range(i):
                assert len(sub(m,a[:j]+a[j+1:i]+a[i+1:]))==m,(m,a,i,j)
    assert n==len(seen)
    if m<=6:
        def slow(a):
            blocks=[s for s in range(1,1<<len(a)) if sum(x for i,x in enumerate(a) if s>>i&1)%m==0]
            return all(s&t for i,s in enumerate(blocks) for t in blocks[:i])
        # Brute-force slow comparison only for m <= 6.
        assert seen=={a for a in combinations_with_replacement(range(m),m+1) if slow(a)}
    print('m',m,'packing-free residue multisets',n,flush=True)

def cube(m,l,e):
    # An exact independent sorted-multiset search. All accessible sums
    # including the empty one are stored in one integer.
    N=m*l
    bad=sum(1<<(m*j) for j in range(l) if j!=e)
    mask=(1<<N)-1
    def extend(left,reach,lo):
        if left==0:return ()
        for x in range(lo,N):
            shifted=(reach<<x&mask)|(reach>>(N-x))
            if shifted&bad:continue
            ans=extend(left-1,reach|shifted,x)
            if ans is not None:return (x,)+ans
        return None
    return extend(m+1,1,1)

def check(max_m,max_N):
    count=Counter()
    for m in range(2,max_m+1):
        check_projections(m)
        for l in range(2,max_N//m+1):
            for e in range(1,l):
                aligned=gcd(m,l,e)==1
                if m<=9 or m*l<=28 or m*l<=40 and l<=3 and m<=12:
                    q=cube(m,l,e)
                    assert (q is not None)==aligned,(m,l,e,q)
                    count['brute-force']+=1
                if aligned:
                    x=next(x for x in range(e,m*l,l) if gcd(x,m)==1)
                    seq=[x]*(2*m-1)
                else:
                    seq=[1]*(m-1)+[1+(e-1)*m]
                sums=set()
                for x in seq:sums.update({(u+x)%(l*m) for u in sums|{0}})
                assert {z for z in sums if z%m==0}=={e*m}
                count['aligned' if aligned else 'obstructed']+=1
    print('PASS',dict(count))
if __name__=='__main__':
    check(int(sys.argv[1]) if len(sys.argv)>1 else 15, int(sys.argv[2]) if len(sys.argv)>2 else 40)
