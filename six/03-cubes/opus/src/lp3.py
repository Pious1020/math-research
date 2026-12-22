# tau* of cube hypergraph (pure averaging) and of cubes+diag (Meng case split + averaging); exact rational check of primal.
import sys, numpy as np
from fractions import Fraction
exec(open('lp.py').read().split("N=int(sys.argv[1])")[0])
def check(N,sets,x):
    w=[Fraction(1)]+[Fraction(v).limit_denominator(1000) for v in x]
    ok=all(sum(w[e] for e in s)>=1 for s in sets)
    return sum(w), ok
for (N,d) in [(24,4),(36,4),(48,4),(30,5),(40,5),(60,5),(24,6),(36,6),(48,6)]:
    C=cubes(N,d); Cm=minimal(C)
    t,res=tau_star(N,Cm); tot,ok=check(N,C,res.x)
    diag=set(frozenset((j*x)%N for j in range(1,d)) for x in range(1,N)); diag={s for s in diag if 0 not in s}
    U=minimal(set(Cm)|diag); t2,res2=tau_star(N,U); tot2,ok2=check(N,list(C)+list(diag),res2.x)
    print(f"N={N} d={d} N/d={N//d} tau*(cubes)={t:.4f} [exact {tot} valid={ok}]  tau*(cubes+diag)={t2:.4f} [exact {tot2} valid={ok2}]",flush=True)
