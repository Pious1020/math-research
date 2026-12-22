from layers_exact import *
from functools import cache
from collections import Counter
from random import Random
import time
rng=Random(9180253)
@cache
def sm(x):
 if x==0:return 0
 if x<0:return sm(-x)
 for p in (2,3,5):
  if x%p==0:return p*sm(x//p)
 return 1

def cuts_of(B,n,top=70,limit=80):
 H=set(B)
 tests=0
 feasible=[i for i in range(1,top+1) if sm(i) not in H and sm(i)<=n]
 result={}
 def branch(seq,S,T,start):
    nonlocal tests
    if len(seq)==6:
        key=tuple(sorted(T))
        if key not in result:result[key]=seq
        return
    for j in range(start,len(feasible)):
        if len(result)>=limit or tests>70000:return
        x=feasible[j]
        V={a+x for a in S}
        tests+=1
        U={sm(a) for a in V}
        if not U&H and max(U)<=n:branch(seq+(x,),V|S,T|U,j)
 branch((),{0},set(),0)
 return result

def model(n,nrounds=60,costcap=0.625):
 D=powers((2,3,5),n)
 cuts=[];rhs=[];desc=[]
 def add(pairs,low,tag):
    cuts.append([pairs.get(j,0) for j in D]);rhs.append(low);desc.append(tag)
 for d in D:
    if d*5<=n:add({d*k:1 for k in range(1,6)},1,('D',d))
    if d>1:
        c={j:d/j for j in D if j%d==0}
        add(c,sum(c.values())-(1-1/6)*15/4,('S',d))
 c={j:1/j for j in D if j%6}
 add(c,5/48-(15/4*5/6-sum(c.values())),('o',))
 import json
 add({d:1 for d in [1,2,3,5,6,8,9,10,16,32]},1,('anchor',))
 best={}
 for seq in json.load(open('cuts300.json')):
    L={0}
    for x in seq:L.update([v+x for v in L])
    kk=tuple(sorted(set(sm(z) for z in L if z)))
    best[kk]=tuple(seq)
    add({j:1 for j in kk},1,('cube',tuple(seq)))
 start=time.perf_counter()
 for it in range(nrounds):
    sol=milp(np.array([1/d for d in D]),integrality=np.ones(len(D)),bounds=Bounds(0,1),constraints=LinearConstraint(csc_matrix(cuts),rhs,np.inf),options=dict(threads=1,time_limit=1,mip_rel_gap=1e-9))
    B=[d for i,d in enumerate(D) if sol.x[i]>.5]
    print('iter',it,'constraints',len(cuts),'bound',sol.fun,'dual',sol.mip_dual_bound,'B',B,round(time.perf_counter()-start,2),flush=True)
    if sol.fun>=costcap-1e-8:break
    res=cuts_of(B,n,40,200)
    if not res:res=cuts_of(B,n,140,100)
    if not res:res=cuts_of(B,n,380,100)
    if not res:break
    for k in sorted(res,key=lambda v:(len(v),max(v),v))[:30]:
        for d in D:
            if d*max(k)>n:break
            kk=tuple(d*i for i in k)
            if kk in best:continue
            best[kk]=tuple(d*i for i in res[k])
            add({j:1 for j in kk},1,('cube',best[kk]))
 print('useful',len(best))
 import json
 with open('cuts2_'+str(n)+'.json','w') as f:json.dump(list(best.values()),f)
 return D,cuts,rhs,desc
if __name__=='__main__':
 import sys
 model(int(sys.argv[1]))
