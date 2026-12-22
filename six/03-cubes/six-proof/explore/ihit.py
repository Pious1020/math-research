from math import prod,lcm
import json,time
from itertools import product
from collections import Counter
from functools import lru_cache
@lru_cache(None)
def sm(x):
    if x==0:return 0
    if x<0:return sm(-x)
    for p in (2,3,5):
        if x%p==0:return p*sm(x//p)
    return 1

def smooth(n):
    return [i for i in range(1,n+1) if sm(i)==i]

def sums(t):
    v={0}
    for a in t:
        v.update([x+a for x in v])
    return frozenset(sm(x) for x in v if x)

def minimise(cuts):
    ans={}
    for S in sorted(cuts,key=lambda s:(len(s),sorted(s))):
        if not any(q<=S for q in ans):ans[S]=cuts[S]
    return ans

anchor=[1,2,3,5,6,8,9,10,16,32]
def init(n):
    ds=smooth(n)
    cuts={frozenset(j*h for j in range(1,6)):('diagonal',h) for h in ds if 5*h<=n}
    return cuts

class Hit:
    def __init__(self,n,cuts):
        self.ds=ds=smooth(n)
        self.L=L=lcm(2880,*ds)
        self.cost={j:L//j for j in ds}
        self.target=5*L//8
        self.cuts=sorted(cuts,key=lambda s:(max(s),len(s),sorted(s)))
        self.all=(1<<len(cuts))-1
        self.erase={j:self.all ^ sum(1<<i for i,s in enumerate(self.cuts) if j in s) for j in ds}
        self.choices=[sorted(s,reverse=True) for s in self.cuts]
        self.memo=set()
        self.steps=0
        self.special=(5*L//48,L//20,5*L//72,5*L//64,L//8)
        self.pruned=Counter()
        self.goal=self.target
        self.picked=[]
    def go(self,live,budget,out):
        if budget<=max(*out[:3],min(out[3:]),0):return None
        if not live:return self.picked[:]
        if (live,budget,out) in self.memo:return None
        self.steps+=1
        if self.steps>1000000:raise RuntimeError('limit')
        i=(live&-live).bit_length()-1
        for x in self.choices[i]:
            b=budget-self.cost[x]
            if b<=0:break
            self.picked.append(x)
            sol=self.go(live&self.erase[x],b,tuple(max(0,o-(self.cost[x] if (x%p if p else x>=8 and x&(x-1)==0) else 0)) for o,p in zip(out,(6,5,3,4,0))))
            self.picked.pop()
            if sol is not None:return sol
        self.memo.add((live,budget,out))
        return None
    def run(self):return self.go(self.all,self.goal,self.special)

def clauses(n,file):
    cuts=init(n)
    for t in json.load(open(file)):
        assert len(t)==6
        S=sums(t)
        if max(S)<=n:cuts[S]=tuple(t)
    return minimise(cuts)

if __name__=='__main__':
 import sys
 n=int(sys.argv[1]);file=sys.argv[2]
 a=clauses(n,file)
 print(len(a),'minimal cuts')
 H=Hit(n,a)
 v=H.run()
 print(H.steps,sorted(v) if v else v, None if v is None else sum(1/d for d in v))

