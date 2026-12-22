import sys
from math import gcd
def parse(line):
    d={}
    for tok in line.split()[1:]:
        x,c=tok.split('^'); d[int(x)]=int(c)
    return d
def rep(d,m,units):
    best=None
    for u in units:
        t=tuple(sorted(((u*x)%m,c) for x,c in d.items()))
        w=sum(x*c for x,c in t)
        key=(w,t)
        if best is None or key<best: best=key
    return best
def fmt(t): return ' '.join(f'{x}^{c}' if c>1 else f'{x}' for x,c in t)
for m in map(int,sys.argv[1:]):
    units=[u for u in range(1,m) if gcd(u,m)==1]
    seen={}
    for line in open(f'exc_k2_m{m}.txt'):
        if not line.startswith('EXC'): continue
        d=parse(line)
        k=rep(d,m,units)
        seen[k]=seen.get(k,0)+1
    print(f'm={m}')
    for (w,t),v in sorted(seen.items(), key=lambda kv:(kv[0][0],kv[0][1])):
        sigma=sum(x*c for x,c in t)%m
        x0=(-sigma)%m
        print('   S =',fmt(t),' x0 =',x0, ' sigma(S)=',sigma, f' orbitsize={v}')
