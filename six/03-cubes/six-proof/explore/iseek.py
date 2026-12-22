from ihit import *
from invariant_explore import cuts_of
import os,sys,time
def solve(n,source,iters=200):
  cuts=clauses(n,source)
  target='itrials'+str(n)+'.json'
  if os.path.exists(target):cuts.update(clauses(n,target))
  st=time.time();cnt=0
  for i in range(iters):
    H=Hit(n,cuts);v=H.run()
    if not v:
        print('proved',i,len(cuts),H.steps);break
    S=set(v)
    res=cuts_of(S,n,45,4)
    if not res:res=cuts_of(S,n,145,10)
    if not res:res=cuts_of(S,n,380,10)
    if i%15==0 or not res:print(i,len(cuts),round(time.time()-st,3),H.steps,len(res),sum(1/d for d in S),sorted(S),flush=True)
    if not res:break
    for key,t in res.items():
        for d in H.ds:
            if d*max(key)>n:break
            cuts[frozenset(d*x for x in key)]=tuple(d*i for i in t)
    cnt+=len(res)
    if (i+1)%25==0:
        json.dump([v for v in cuts.values() if len(v)==6],open(target,'w'))
  json.dump([v for v in cuts.values() if len(v)==6],open(target,'w'))
if __name__=='__main__':solve(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]))
