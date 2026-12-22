#!/usr/bin/env python3
"""Switch-lemma counts for the short range a<=14 (stdlib only, independent of parent code).
For every partition pi of [a] count switches (B,C): B in pi, C nonempty subset of B,
|C|<=2, |B\\C|<=2, sum(C) in [a+1,h]. For P>=81 we have h>=40>2a-1, so only sum(C)>a matters."""
from itertools import combinations
def is_pow3(x):
    while x>1 and x%3==0: x//=3
    return x==1
def partitions(S):
    S=sorted(S)
    if not S: yield []; return
    x=S[-1]; rest=S[:-1]
    for r in (0,1,2):
        for Y in combinations(rest,r):
            if is_pow3(x+sum(Y)):
                R=[z for z in rest if z not in Y]
                for p in partitions(R): yield p+[tuple(sorted(Y+(x,)))]
def switches(pi,a,h):
    out=[]
    for B in pi:
        for r in (1,2):
            for C in combinations(B,r):
                if len(B)-r<=2 and a<sum(C)<=h: out.append((B,C))
    return out
if __name__=='__main__':
    for a in [4]+list(range(6,15)):
        ps=list(partitions(range(1,a+1)))
        tot=sum(1+len(switches(p,a,40)) for p in ps)
        print(f'a={a:2d} f(a)={len(ps)} lower bound f(P-1-a)>={tot}')
        for p in ps:
            print('    pi =',sorted(p),' switches:',[(B,C) for B,C in switches(p,a,40)])
