from perms import *
from itertools import product
from functools import cache
@cache
def ranks(k):
    return tuple(t for c in range(1,k+1) for t in product(range(c),repeat=k) if len(set(t))==c)
def norm(t):
    s=sorted(set(t))
    return tuple(s.index(z)for z in t)
@cache
def gaps(n,extra):
    return tuple((q,p) for q in ranks(n-1)
                 for p in (pr(max(q)+1) if extra else [tuple(range(max(q)+1))]))
def image(ranks,p,t):
    d=tuple(min(ranks[i:j]) for i,j in zip(t,t[1:]))
    return norm(d),norm(tuple(p[z]for z in sorted(set(d))))
@cache
def table(n,k,extra):
    ids={x:i for i,x in enumerate(gaps(k,extra))}
    return tuple(tuple(ids[image(d,p,t)] for t in subsets(n,k)) for d,p in gaps(n,extra))
@cache
def word(n,k,extra,g):
    return tuple(bits(g>>i&1 for i in x)for x in table(n,k,extra))
def make_options(t,g,d,extra):
    O=[]
    for f in (0,63):
        c=set()
        for i,(a,b) in enumerate(zip(word(4,3,extra,g),word(4,3,extra,d))):
            r=f|(a<<6)|(b<<10)
            if SIX[r]==t:c.add(-1-i)
            if SIX[r|16384]==t:c.add(1+i)
        if not c:return None
        O.append(list(c))
    return O
@cache
def bad(t,g,extra):
    out=set()
    for r,q in zip(word(5,3,extra,g),table(5,4,extra)):
        for b in range(32):
            if SIX[(b<<10)|r]!=t:continue
            terms={(-1-i if b>>j&1 else i+1) for j,i in enumerate(q)}
            if any(-i in terms for i in terms):continue
            out.add(tuple(sorted(terms)))
    return list(out)

def solve(t,extra):
    cap=1<<len(gaps(3,extra))
    clauses=set()
    hit=0
    for g in range(cap):
        for d in range(g):
            O=make_options(t,g,d,extra)
            if not O:continue
            hit+=1
            with Solver(name='cadical195',bootstrap_with=O+bad(t,g,extra)+bad(t,d,extra)+list(clauses)) as s:
                while s.solve():
                    G=sum(1<<(i-1) for i in s.get_model() if i>0)
                    flag=False
                    for ic,q in enumerate(table(6,4,extra)):
                        if SIX[bits((G>>j)&1 for j in q)]==t:
                            c=tuple(sorted({(-1-i if G>>i&1 else 1+i) for i in q}))
                            if c in clauses:continue
                            clauses.add(c)
                            s.add_clause(c)
                            flag=True
                    if not flag:return (g,d,G),hit,len(clauses)
    return None,hit,len(clauses)

if __name__=='__main__':
    st=time.time()
    out={}
    for extra in [False,True]:
        print('counts',extra,[len(gaps(n,extra))for n in range(3,7)])
        for t in [0,1,20,23,29,35]:
            if t in out:continue
            r,x,y=solve(t,extra)
            print(t,r,x,y,round(time.time()-st,3),flush=True)
            if r:out[t]=(extra,*r)
    (H/'gaps.json').write_text(json.dumps(out))
