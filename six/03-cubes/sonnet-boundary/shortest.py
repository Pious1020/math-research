import sys, itertools
from math import gcd
def parse(line):
    d={}
    for tok in line.split()[1:]:
        x,c=tok.split('^'); d[int(x)]=int(c)
    return d
def min_zero_sum_len(d,m):
    # DP over multiset: minimal number of elements of a nonempty zero-sum sub-multiset
    INF=10**9
    # best[r] = min length of nonempty sub-multiset with sum r (mod m)
    best=[INF]*m
    for x,c in d.items():
        for _ in range(c):
            nb=best[:]
            for r in range(m):
                if best[r]<INF:
                    t=(r+x)%m
                    if best[r]+1<nb[t]: nb[t]=best[r]+1
            t=x%m
            if 1<nb[t]: nb[t]=1
            best=nb
    return best[0]
for m in map(int,sys.argv[1:]):
    from collections import Counter
    cnt=Counter()
    for line in open(f'exc_k2_m{m}.txt'):
        if not line.startswith('EXC'): continue
        d=parse(line)
        cnt[min_zero_sum_len(d,m)]+=1
    print(m, dict(cnt), 'm/2 =',m//2)
