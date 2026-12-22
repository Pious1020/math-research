from layers import Model, powers
from math import prod,lcm
import sys,warnings
import numpy as np

class Rec(Model):
    def growth(self,cap=100):
        parts={0:[1],1:[2],2:[3,4],3:[4,6,8],4:[5,8,9,12,16],5:[6,10,12,16,18,24,32]}
        # existence of k-cube in hG with <= m distinct sums (including zero)
        Q=lambda h,k,m: ('Q',h,k,m)
        for a in self.d:
            if a>cap: break
            for k in range(1,6):
                for i,m in enumerate(parts[k]):
                    if k==5 and m==6:continue
                    q=Q(a,k,m)
                    if i and not (k==5 and i==1):
                        self.row([(q,1),(Q(a,k,parts[k][i-1]),-1)],0,('larger',q))
                    for p in self.primes:
                        if a%p==0:
                            self.row([(Q(a//p,k,m),1),(q,-1)],0,('parent',q,p))
                    if k>1:
                        above=next((j for j in parts[k-1] if j>=m-1),parts[k-1][-1])
                        self.row([(Q(a,k-1,above),1),(q,-1)],0,('shorten',q))
            for S,rad in zip(self.sets,self.rad):
                for r in range(1,5):
                    if a*rad*max(self.part(j) for j in range(1,r+1))>self.bound: continue
                    tau=a*rad*self.part(lcm(*range(1,r+1)))
                    l=self.lines(a,S,r)
                    for k in range(0,7-r):
                        if k and tau>cap:continue
                        for m in parts[k]:
                            if k==5 and m==6:continue
                            terms=l[:]
                            if k+r<6:terms.append((Q(a,k+r,(r+1)*m),1/m))
                            if k:terms.append((Q(tau,k,m),-1/m))
                            self.row(terms,0 if k else 1,('grow',a,rad,r,tau,k,m))
        # If a diagonal exists deep inside a subgroup, propagate up even from beyond the cap.
        for a in self.d:
            if a<=cap:continue
            for r in (2,3,4):
                for h in self.d:
                    if h>cap:break
                    if a%h:continue
                    for S,rad in zip(self.sets,self.rad):
                        if a*rad*max(self.part(j) for j in range(1,r+1))<=self.bound:
                            self.row(self.lines(a,S,r)+[(Q(h,r,r+1),1)],1,('deep',a,rad,r,h))
def run(primes,top,cap=60,tm=10):
    M=Rec(primes,top)
    M.basic();M.growth(cap)
    res=M.solve(tm)
    M.show(res)
    if res.x is not None:
        print("Minima",[(d,[min([z[3] for z in M.indices if z[:3]==('Q',d,r) and M.val(z)>.5],default=None) for r in (2,3,4,5)]) for d in M.d if d<=cap][:16])
    return M,res
if __name__=='__main__':
    warnings.filterwarnings("ignore",message="Unrecognized options")
    for mode in sys.argv[3:]:run(tuple(map(int,mode)),int(sys.argv[1]),int(sys.argv[2]))
