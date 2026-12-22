import sys
from math import gcd
def parse(line):
    d={}
    for tok in line.split()[1:]:
        x,c=tok.split('^'); d[int(x)]=int(c)
    return d
def rep(d,m,units):
    # representative minimizing (weight, lexicographic) under unit multiplication
    best=None
    for u in units:
        t=tuple(sorted(((u*x)%m,c) for x,c in d.items()))
        w=sum(x*c for x,c in t)
        key=(w,t)
        if best is None or key<best: best=key
    return best
for m in map(int,sys.argv[1:]):
    units=[u for u in range(1,m) if gcd(u,m)==1]
    seen={}
    for line in open(f'exc_k2_m{m}.txt'):
        if not line.startswith('EXC'): continue
        d=parse(line)
        k=rep(d,m,units)
        seen[k]=seen.get(k,0)+1
    print(f'm={m}: {sum(seen.values())} multisets, {len(seen)} orbits (phi={len(units)})')
    for (w,t),v in sorted(seen.items(), key=lambda kv:(kv[0][0],kv[0][1])):
        print('   ', ' '.join(f'{x}^{c}' for x,c in t), f' weight={w} orbitsize={v}')
