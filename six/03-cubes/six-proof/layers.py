"""Exploratory local necessary conditions for a minimal 6-cube obstruction."""
import math,itertools,sys
from collections import defaultdict
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import coo_matrix
import numpy as np

def powers(primes,bound):
    out=[1]
    for p in primes:
        t=out[:]
        while t:
            t=[p*j for j in t if p*j<=bound]
            out+=t
    return sorted(out)


class Model:
    def __init__(self,primes,top):
        self.primes=primes
        self.d=powers(primes,top)
        self.bound=top
        self.sets=[a for k in range(len(primes)+1) for a in itertools.combinations(primes,k)]
        self.rad=[math.prod(a) for a in self.sets]
        self.rows=[]; self.indices={}
        self.rhs=[]; self.tags=[]; self.gates={}
    def part(self,v):
        res=1
        for p in self.primes:
            while v%p==0:
                v//=p;res*=p
        return res
    def row(self,pairs,low,tag):
        r=defaultdict(float)
        for x,c in pairs:
            if x not in self.indices: self.indices[x]=len(self.indices)
            r[self.indices[x]]+=c
        self.rows.append(r)
        self.rhs.append(low)
        self.tags.append(tag)
    def b(self,j): return ('b',j)
    def z(self,j,r):return ('z',j,r)
    def layer(self,d,S):
        t=math.prod(1-1/p for p in S)
        return [(self.b(d*math.prod(F)),(-1)**len(F)/(math.prod(F)*t)) for F in self.sets if set(F)<=set(S)]
    def lines(self,d,S,r):
        return [pair for i in range(1,r+1) for pair in self.layer(d*self.part(i),S)]
    def basic(self):
        for d in self.d:
            if d>1: self.row([(self.b(d),1)],1/6,('sub',d))
            for S,rad in zip(self.sets,self.rad):
                if d*rad>self.bound: continue
                if S:
                    a=self.layer(d,S)
                    self.row(a,0,('layer',d,rad))
                    self.row([(x,-c)for x,c in a],-1,('cap',d,rad))
                if max(d*rad*self.part(i) for i in range(1,6))<=self.bound:
                    self.row(self.lines(d,S,5),1,('diag',d,rad))
    def extra(self,outer=(1,2,3,4),tmax=300):
        needed=set()
        for d in self.d:
            for S,rad in zip(self.sets,self.rad):
                for r in outer:
                    h=d*rad*self.part(math.lcm(*range(1,r+1)))
                    if h>min(tmax,self.bound):continue
                    l=self.lines(d,S,r)
                    rule={1:[(0,5,1/32),(0,4,1/16),(0,3,1/8),(4,0,1/10)],
                          2:[(4,0,1/5),(0,4,1/8)],
                          3:[(3,0,1/4),(0,3,1/6)],
                          4:[(2,0,1/3)]}[r]
                    for j,v,c in rule:
                        if r==1 and (v==3 or v==4): continue
                        if r==1 and j==4:continue
                        key=self.z(h,j) if j else ('density',h,v)
                        self.row(l+[(key,-c)],0,('extend',d,rad,r,key))
                        needed.add(key)
        for key in sorted(needed):
            kind,h,p=key
            if kind=='density':
                denom={3:3,4:4,5:8}[p]
                self.row([(self.b(h),denom),(key,1)],1,('close',h,p))
            else:
                self.row([(self.b(h),{2:3,3:4,4:10,5:11}[p]),(key,1)],1,('D',h,p))
                for d in self.d:
                    if d%h:continue
                    for S,rad in zip(self.sets,self.rad):
                        if max(d*rad*self.part(i) for i in range(1,p+1))<=self.bound:
                            self.row(self.lines(d,S,p)+[(key,1)],1,('in',h,d,rad,p))
                for q in self.primes:
                    y=self.z(h*q,p)
                    if y in needed: self.row([(key,1),(y,-1)],0,('nest',key,y))
    def solve(self,limit=5):
        n=len(self.indices)
        r,c,v=zip(*[(i,j,x)for i,row in enumerate(self.rows)for j,x in row.items()if x])
        A=coo_matrix((v,(r,c)),shape=(len(self.rows),n)).tocsc()
        obj=np.zeros(n);obj[self.indices[self.b(1)]]=1
        return milp(obj,integrality=[int(x[0]!='b') for x in self.indices],bounds=Bounds(0,1),
                    constraints=LinearConstraint(A,self.rhs,np.inf),
                    options=dict(time_limit=limit,mip_rel_gap=1e-9,threads=1))
    def show(self,res):
        print('P',self.primes,'bound',self.bound,'rows',len(self.rows),'n',len(self.indices),'obj',res.fun,'status',res.status,'dual',getattr(res,'mip_dual_bound',0))
        if res.x is None:return
        self.val=lambda key:res.x[self.indices[key]]
        for d in self.d:
            if d>90:continue
            b=self.val(self.b(d))
            print(f'{d}={b:.4f}',end='  ')
        print()
        for d in self.d:
            if d>65:continue
            for S,rad in zip(self.sets,self.rad):
                if not S or d*rad>self.bound:continue
                v=sum(self.val(x)*c for x,c in self.layer(d,S))
                if len(S)==len(self.primes): print(f'[{d}]={v:.4f}',end='  ')
        print()
        print("Excluded diagonals",[(z[1],z[2]) for z in self.indices if z[0]=='z' and z[1]<80 and self.val(z)<0.5])

if __name__=='__main__':
    import warnings
    warnings.filterwarnings("ignore",message="Unrecognized options")
    top=int(sys.argv[1])
    for mode in sys.argv[2:]:
        M=Model(tuple(int(x) for x in mode),top)
        M.basic();M.extra(outer=(2,3,4))
        result=M.solve()
        M.show(result)
