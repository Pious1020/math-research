from layers import powers
from itertools import product
from math import prod,gcd
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csc_matrix
import warnings
warnings.filterwarnings('ignore',message="Unrecognized options")
def run(n,extra=(),sub=True):
 D=powers((2,3,5),n)
 C={d:i for i,d in enumerate(D)}
 cuts=[];rhs=[]
 for d in D:
    if d*5<=n:
        cuts.append([int(j in {k*d for k in range(1,6)}) for j in D]);rhs.append(1)
    if d>1 and sub:
        cuts.append([d/j if j%d==0 else 0 for j in D]);rhs.append(sum(cuts[-1])-(1-1/6)*15/4)
 for e in extra:cuts.append([int(j in e) for j in D]);rhs.append(1)
 sol=milp(np.array([1/d for d in D]),integrality=np.ones(len(D)),bounds=Bounds(0,1),constraints=LinearConstraint(csc_matrix(cuts),rhs,np.inf),options=dict(threads=1,time_limit=3))
 B=[d for i,d in enumerate(D) if sol.x[i]>.5];return sol.fun,B
if __name__=='__main__':
 for n in (50,120,300,1000,3000,10000,30000):
    v,B=run(n);print(n,v,v*4/15,B[:28],flush=True)
