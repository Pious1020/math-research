"""Choose a diagonal x of a prescribed type, then y, conditioning on x."""
from functools import cache
from itertools import product
from math import prod,comb
from layers import Model
from signed import Signed
import warnings,sys

def val(p,x):
    if not x:return 100
    n=0
    while x%p==0:n+=1;x//=p
    return n

@cache
def table(p,r,s,Xmax,Ymax):
    # X is an exact layer, y is free or constrained to one layer.
    # The mixed sums are (i+uj)x + jy, i=0..r, j=1..s.
    ans=[]
    for v in range(Xmax+1):
        for e in range(Ymax+1):
            for layer in (0,1):
                for u in range(p**max(0,e+layer-v)):
                    terms=[]
                    for j in range(1,s+1):
                        ey=e+val(p,j)
                        for i in range(r+1):
                            ex=v+val(p,i+u*j)
                            if ex<ey:
                                # Shifted set has fixed valuation ex, occupies only a fraction of that layer
                                terms.append((p**ex,1,(p-1 if not layer else p)*p**(ey-ex-1)))
                            elif ex==ey and layer:
                                # All classes except one mod p, at depth ey
                                if p==2:terms.append((p**(ey+1),0,1))
                                else:terms.append((p**ey,0,p/(p-1)))
                            else:
                                terms.append((p**ey,layer,1))
                    ans.append((v,e,layer,u,tuple(terms)))
    unique={(v,t):(v,e,l,u,t) for v,e,l,u,t in ans}
    return list(unique.values())

class Stage(Signed):
    def setup(self,caps,outer=(1,2,3,4)):
        ps=self.primes
        self.poss=[]
        for r in outer:
            s=6-r
            inputs=[table(p,r,s,*caps[p]) for p in ps]
            print('local',r,[len(x) for x in inputs],flush=True)
            seen=set()
            for choice in product(*inputs):
                a=prod(p**c[0] for p,c in zip(ps,choice))
                if max(a*prod(ps)*self.part(j) for j in range(1,r+1))>self.bound:continue
                terms=[]
                for arr in zip(*(c[-1] for c in choice)):
                    d=prod(x[0] for x in arr)
                    S=tuple(p for p,x in zip(ps,arr) if x[1])
                    if d*prod(S)>self.bound:break
                    terms.append((d,S,prod(x[2] for x in arr)))
                else:
                    key=(a,tuple(sorted(terms)))
                    if key in seen:continue
                    seen.add(key)
                    self.poss.append((r,a,key[1],[c[:4] for c in choice]))
        self.added=set()
        self.gate=set()
    def sep(self,sol):
        def b(d,S):
            return sum(c*sol.x[self.indices[x]] for x,c in self.layer(d,S))
        b=cache(b)
        cost=cache(lambda r,a:sum(b(a*self.part(j),self.primes) for j in range(1,r+1)))
        out={}
        for ix,(r,a,terms,choices) in enumerate(self.poss):
            if ix in self.added:continue
            gate=('first',r,a)
            if cost(r,a)>=1-1e-7 and (gate not in self.indices or sol.x[self.indices[gate]]<.5):continue
            y=sum(b(d,S)*v for d,S,v in terms)
            if y<1-1e-7:
                out.setdefault((r,a),[]).append((y,ix))
        for (r,a),items in out.items():
            gate=('first',r,a)
            if gate not in self.gate:
                self.row(self.lines(a,self.primes,r)+[(gate,1)],1,gate)
                self.gate.add(gate)
            for y,ix in sorted(items)[:20]:
                _,_,terms,choices=self.poss[ix]
                self.added.add(ix)
                self.row([(x,c*v) for d,S,v in terms for x,c in self.layer(d,S)]+[(gate,-1)],0,('second',r,a,choices))
        return len(out)

def run(ps,bound,mode,tm,prec):
    M=Stage(ps,bound)
    M.basic()
    if mode:
        M.growth(mode);M.signed(mode)
    caps={2:(3,3),3:(2,2),5:(2,1)} if prec==1 else {2:(4,4),3:(3,3),5:(2,2)}
    M.setup(caps)
    print('patterns',len(M.poss))
    for z in range(12):
        sol=M.solve(tm)
        if sol.x is None:break
        nc=M.sep(sol)
        print(z,sol.fun,nc,'groups',len(M.added),'cuts',flush=True)
        if not nc:break
    M.show(sol)
    return M,sol
if __name__=='__main__':
    warnings.filterwarnings("ignore",message="Unrecognized options")
    for p in sys.argv[5:]:
        run(tuple(map(int,p)),int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]))

