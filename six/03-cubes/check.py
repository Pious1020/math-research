"""A finite quotient test with all multiset generators, including repetitions."""
from itertools import combinations_with_replacement
from collections import Counter
from math import comb

def verify():
    blocked={0,4,12}
    histogram=Counter()
    for a in combinations_with_replacement(range(16),5):
        for mask in range(1,32):
            r=sum(a[i] for i in range(5) if mask>>i&1)%16
            if r in blocked:
                histogram[r]+=1
                break
        else:raise ValueError(a)
    A={i for i in range(80) if i%16 not in blocked}
    assert len(A)==65 and len(A)*5>4*80 and sum(histogram.values())==comb(20,5)
    print('All',sum(histogram.values()),'multisets hit B. First-hit frequencies',dict(histogram))
    print('N=80, d=5, |A|=',len(A),'>',4*80//5)
    B3={0,4,8,12,20,28,36}
    assert all(any(t*x%40 in B3 for t in range(1,5)) for x in range(40))
    W=[1,1,1,13,16]
    sums={sum(W[i] for i in range(5) if mask>>i&1)%40 for mask in range(1,32)}
    assert not sums&B3
    print('Multiplier example',40-len(B3),'>32. Cube sums',sorted(sums))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    verify()
