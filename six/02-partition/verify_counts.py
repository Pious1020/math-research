#!/usr/bin/env python3
"""Independent verifier for all finite claims in classification.md. Standard library only."""
import json
from functools import lru_cache
from itertools import chain,combinations
from pathlib import Path
if not __debug__:raise SystemExit('Enable assertions.')
data=json.loads(Path(__file__).with_name('counts-certificate.json').read_text())
targets={1,3,9,27,81,243}
@lru_cache(None)
def count(bits):
    if bits==0:return 1
    top=bits.bit_length()
    B=bits^(1<<(top-1))
    S=[i for i in range(1,top) if B & 1<<(i-1)]
    return sum(count(B-sum(1<<(y-1) for y in Y))
               for r in range(3) for Y in combinations(S,r) if top+sum(Y) in targets)
counts=[count((1<<n)-1) for n in range(27)]
assert counts==data['small_counts']==[1,1,1,1,1,1,2,1,1,1,1,1,1,2,1,20,17,56,95,33,11,2,7,1,2,1,1]
print('Exact counts',counts)
def intervals(name,j,c):
    L=[(i,0,0) for i in range(1,c+1)]
    if name=='low':return L+[(i,1,0) for i in range(-c,j+1)]
    if name=='short':return L+[(i,0,1) for i in range(-c,-j)]
    return L+[(i,1,0) for i in range(-c,c+1)]+[(i,-1,1) for i in range(-c,-j)]
rows=[('low',[4,6,7],[5,6,7]),('short',[4,*range(6,15)],[6,7,9,9,10,12,12,16,14,16]),
      ('near',[-6,-4,-3,-2,-1,0,1,2,3,5],[7,5,3,3,2,3,3,4,6,7])]
allowed={(x,0,0) for x in targets}|{(0,1,0),(0,3,0),(0,0,1)}
for name,js,cs in rows:
    assert set(map(int,data['templates'][name]))==set(js)
    for j,c in zip(js,cs,strict=True):
        S=intervals(name,j,c)
        seen=set()
        for cert in data['templates'][name][str(j)]:
            assert sorted(map(tuple,chain(*cert)))==sorted(S)
            for B in cert:
                assert 1<=len(B)<=3 and tuple(map(sum,zip(*B))) in allowed
            seen.add(frozenset(frozenset(map(tuple,B)) for B in cert))
        assert len(seen)==3
    print('PASS',name,len(js),'sets, 3 distinct covers each')
for N,Q in [(4,9),(7,27),(10,27),(13,27)]:
    seen=set()
    for pairs,blocks in data['involutions'][str(N)]:
        assert sorted(chain(*pairs))==list(range(1,2*N-1)) and all(len(b)==2 for b in pairs)
        S={sum(pair)-2*N-1 for pair in pairs}|{2*N-2}
        assert len(S)==N and all(abs(x)<=2*N-2 and Q-x not in S for x in S)
        assert sorted(S)==sorted(chain(*blocks))
        assert all(len(b) in (1,3) and sum(b)==0 for b in blocks)
        seen.add(frozenset(frozenset(b) for b in pairs))
    assert len(seen)==3
    print('PASS Q =',Q,'N =',N,'3 distinct involutions')
print('ALL CHECKS PASS')
