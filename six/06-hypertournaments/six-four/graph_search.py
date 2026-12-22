"""Discovery with ordered simple graphs. Verification does not require PySAT."""
import time
from pairs import *
from pysat.solvers import Solver

@cache
def ban(t):
    d=[[] for _ in range(1024)]
    for i,u in enumerate(SIX):
        if t==u:d[i&1023].append(i>>10)
    return d

def clause(h,p):
    c={(-i-1 if h>>j&1 else i+1) for j,i in enumerate(p)}
    if any(-x in c for x in c):return None
    return tuple(sorted(c))

@cache
def root(t,g):
    d=ban(t)
    out=set()
    for a,b in zip(restrict(5,3),restrict(5,4)):
        r=bits(g>>i&1 for i in a)
        for f in d[r]:
            c=clause(f,b)
            if c is not None:out.add(c)
    return sorted(out,key=len)

def search(t):
    past=set(); calls=0; n=0
    tables=[words4(z) for z in range(256)]
    for g in range(256):
      for d in range(g):
        E=[[],[],[],[]]
        for i,(x,y) in enumerate(zip(tables[g],tables[d])):
            k=x*64+y*1024
            for j,r in enumerate((0,63,i,63^i)):
                if SIX[k+r]==t:E[j].append(-i-1)
                if SIX[k+r+16384]==t:E[j].append(i+1)
        if not all(E):continue
        n+=1
        with Solver(name='cadical195',bootstrap_with=E+root(t,g)+root(t,d)+list(past)) as s:
            while s.solve():
                calls+=1
                G=sum(1<<(j-1) for j in s.get_model() if 0<j<=64)
                bad=0
                for q in restrict(6,4):
                    c=bits(G>>j&1 for j in q)
                    if SIX[c]!=t:continue
                    a=clause(c,q)
                    if a not in past:
                        past.add(a)
                        s.add_clause(a)
                        bad+=1
                        if bad==60:break
                if not bad:return (g,d,G),n,calls,len(past)
    return None,n,calls,len(past)
if __name__=='__main__':
 st=time.time()
 out={}
 for t in (20,23,0):
    ans,n,c,sz=search(t)
    if ans:out[t]=ans
    print(t,ans,n,c,sz,round(time.time()-st,3),flush=True)
    (H/'graph_extra.json').write_text(json.dumps(out))
