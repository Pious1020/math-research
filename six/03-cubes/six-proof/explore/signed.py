"""MILP inequalities from cubes x,...,x,y_1-x,...,y_s-x."""
from recursive import Rec
from math import prod,lcm,comb
import sys,warnings

class Signed(Rec):
    def signed(self,cap=75):
        parts={1:[(1,)],2:[(2,),(1,1)],3:[(3,),(2,1),(1,1,1)]}
        Q=lambda h,k,m: ('Q',h,k,m)
        for a in self.d:
            if a>cap:break
            for S,rad in zip(self.sets,self.rad):
                for r,s in [(3,3),(4,2),(3,2),(2,2),(4,1),(3,1),(2,1),(1,1)]:
                    tau=a*rad*self.part(lcm(*range(1,max(r-1,s)+1)))
                    if tau>cap or a*rad*max(self.part(i) for i in range(1,r+1))>self.bound: continue
                    def rule(weights,m):
                        terms=[]
                        for i in range(1,r+1):
                            count=sum(weights[j] for j in range(0,min(r-i,s)+1)) + sum(weights[i:])
                            for x,v in self.layer(a*self.part(i),S):
                                terms.append((x,count*v))
                        size=(r+1)*sum(weights)
                        terms.append((Q(tau,s,m),-1))
                        if r+s<6:terms.append((Q(a,r+s,size),1))
                        self.row(terms,0,('signed',a,rad,r,s,tau,m))
                    rule([1]*(s+1),s+1)
                    if s>=2:rule([comb(s,j) for j in range(s+1)],2**s)
                    if s==3:rule([1,2,2,1],6)

def run(primes,top,cap=60,tm=10):
    M=Signed(primes,top)
    M.basic();M.growth(cap);M.signed(cap)
    res=M.solve(tm)
    M.show(res)
    if res.x is not None:
        print("Minima",[(d,[min([z[3] for z in M.indices if z[:3]==('Q',d,r) and M.val(z)>.5],default=None) for r in (2,3,4,5)]) for d in M.d if d<=cap][:16])
    return M,res
if __name__=='__main__':
    warnings.filterwarnings("ignore",message="Unrecognized options")
    for mode in sys.argv[4:]:run(tuple(map(int,mode)),int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]))

