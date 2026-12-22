import sys
from math import gcd
def parse(line):
    d={}
    for tok in line.split()[1:]:
        x,c=tok.split('^'); d[int(x)]=int(c)
    return d
def canon(d,m,units):
    best=None
    for u in units:
        t=tuple(sorted(((u*x)%m,c) for x,c in d.items()))
        if best is None or t<best: best=t
    return best
for m in map(int,sys.argv[1:]):
    units=[u for u in range(1,m) if gcd(u,m)==1]
    seen={}
    for line in open(f'exc_k2_m{m}.txt'):
        if not line.startswith('EXC'): continue
        d=parse(line)
        seen.setdefault(canon(d,m,units),0)
        seen[canon(d,m,units)]+=1
    print(f'm={m}: {sum(seen.values())} multisets, {len(seen)} orbits under units (phi={len(units)})')
    for k,v in sorted(seen.items()):
        print('   ', ' '.join(f'{x}^{c}' for x,c in k), ' orbit-size-in-list', v)
