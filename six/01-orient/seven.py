"""Independently verify the order-seven refutation, using only Python 3.

Read an untrusted graph6 list, confirm every listed orientation, and expand to
all 7! labellings. Test every labelled graph by counting edges across every cut.
"""
from itertools import permutations,combinations
from pathlib import Path
from collections import Counter

n=7
edges=list(combinations(range(n),2))
rank={e:i for i,e in enumerate(edges)}
perm_images=[[1<<rank[tuple(sorted((p[a],p[b])))] for a,b in edges]
             for p in permutations(range(n))]
cuts=sorted([sum(1<<i for i,(a,b) in enumerate(edges) if ((s>>a)^(s>>b))&1)
             for s in range(1,1<<(n-1))],key=int.bit_count)

def verify(line):
    nn,m,d,bits,g6=line.split()
    m,d,h=int(m),int(d),int(bits,16)
    assert nn=='7' and g6[0]=='F' and len(g6)==5 and 0<=h<1<<m and 2<=d<=6
    digits=''.join(format(ord(c)-63,'06b') for c in g6[1:])
    assert len(digits)==24 and digits[21:]=='000'
    pairs=[(a,b) for b in range(n) for a in range(b) if int(digits[b*(b-1)//2+a])]
    assert len(pairs)==m
    D=[[0 if i==j else 100 for j in range(n)] for i in range(n)]
    for k,(i,j) in enumerate(pairs):
        if (h>>k)&1: i,j=j,i
        D[i][j]=1
    for k in range(n):
        for i in range(n):
            for j in range(n):D[i][j]=min(D[i][j],D[i][k]+D[k][j])
    assert max(map(max,D))==d
    inds=[rank[e] for e in pairs]
    mask=sum(1<<i for i in inds)
    assert all((mask&c).bit_count()>=2 for c in cuts)
    assert (m<14 or d<=3) and (m<11 or d<=4)
    return inds

def main():
    seen=bytearray(1<<21)
    rows=Counter()
    for row in (Path(__file__).resolve().parent/'agy/n7_exact.txt').read_text().splitlines():
        inds=verify(row)
        orbit={sum(p[i] for i in inds) for p in perm_images}
        assert not any(seen[g] for g in orbit)
        for g in orbit:seen[g]=1
        rows[len(inds)]+=1
    assert sum(rows.values())==502
    for mask,is_listed in enumerate(seen):
        if not is_listed:
            assert any((mask&c).bit_count()<2 for c in cuts),mask
    print('PASS',len(seen),'labelled graphs,',sum(seen),'bridgeless,',sum(rows.values()),'orbits')
    print('by size',dict(sorted(rows.items())))
    for d,m in [(3,14),(4,11)]:
        print('diameter',d,'threshold',m,'oriented orbits',sum(v for e,v in rows.items() if e>=m))

if __name__=='__main__':
    if not __debug__: raise SystemExit('Run without -O')
    main()
