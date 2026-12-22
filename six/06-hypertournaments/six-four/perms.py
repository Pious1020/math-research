from pairs import *
from pysat.solvers import Solver
from itertools import permutations
import time
missing=[0,1,2,3,4,5,6,7,8,14,20,23,29,30,34,35,38,39,44,45]

@cache
def pr(n):return tuple(permutations(range(n)))
@cache
def sub(P):
    return pr(len(P)).index(tuple(sorted(P).index(p)for p in P))
@cache
def restrictp(n,k):
    return tuple(tuple(sub(tuple(p[i] for i in a)) for a in subsets(n,k)) for p in pr(n))
@cache
def four_3(g):
    return tuple(bits((g>>j)&1 for j in p)for p in restrictp(4,3))

@cache
def oriented(n):
    return tuple(bits(int(p[i]>p[j])for i,j in subsets(n,2)) for p in pr(n))
def options(t,g,d):
    O=[]
    for f in (0,63,-1,-2):
        choices=set()
        for i,(x,y,r) in enumerate(zip(four_3(g),four_3(d),oriented(4))):
            word=((r if f==-1 else r^63 if f==-2 else f) | (x<<6)|(y<<10))
            if SIX[word]==t:choices.add(-1-i)
            if SIX[word|16384]==t:choices.add(i+1)
        if not choices:return None
        O.append(list(choices))
    return O

@cache
def badroot(t,g):
    out=set()
    for A,B in zip(restrictp(5,3),restrictp(5,4)):
        r=bits(g>>i&1 for i in A)
        for f in range(32):
            if SIX[r|(f<<10)]!=t:continue
            c=tuple(sorted(set(i+1 if not (f>>j&1) else -i-1 for j,i in enumerate(B))))
            if any(-j in c for j in c):continue
            out.add(c)
    return sorted(out)

def search(t):
    past=set(); calls=0; n=0
    for g in range(64):
      for d in range(g):
        O=options(t,g,d)
        if O is None:continue
        n+=1
        with Solver(name='cadical195',bootstrap_with=O+badroot(t,g)+badroot(t,d)+list(past)) as s:
            while s.solve():
                calls+=1
                H=sum(1<<(j-1) for j in s.get_model() if 0<j<=24)
                bad=False
                for r in restrictp(6,4):
                    c=bits(H>>j&1 for j in r)
                    if SIX[c]!=t:continue
                    clause=tuple(sorted(set((j+1)*(1-2*(H>>j&1)) for j in r)))
                    past.add(clause)
                    s.add_clause(clause)
                    bad=True
                if not bad:return (g,d,H),n,calls,len(past)
    return None,n,calls,len(past)
if __name__=='__main__':
 st=time.time()
 out={}
 for t in missing:
    ans,n,c,sz=search(t)
    if ans:out[t]=ans
    print(t,ans,n,c,sz,round(time.time()-st,3),flush=True)
 print('left',sorted(set(missing)-out.keys()))
 (H/'permutations.json').write_text(json.dumps(out))

