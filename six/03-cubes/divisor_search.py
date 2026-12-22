from math import gcd,prod
from itertools import combinations
from functools import lru_cache
def find_cube(n,d,B):
    bad=sum(1<<a for a in B)
    mask=(1<<n)-1
    def rec(k,s,start):
        for i in range(start,n):
            shift=(s<<i&mask)|(s>>(n-i))
            if shift&bad:continue
            if k==1:return (i,)
            r=rec(k-1,s|shift,i)
            if r:return (i,)+r
        return ()
    # choose a normalized first generator in each divisor class
    for i in range(1,n):
        if n%i or (bad>>i)&1:continue
        r=rec(d-1,1|(1<<i),1)
        if r:return (i,)+r
    return ()
def div(n):
 return [x for x in range(1,n+1) if n%x==0]
def sets(d,n):
 ds=div(n)
 size={i:sum(1 for a in range(n) if gcd(a,n)==i) for i in ds}
 hyper={i:{gcd(a*i,n) for a in range(1,d)} for i in ds}
 def go(B,D,weight):
  if weight*d>=n: return
  if not D:
   yield frozenset(B)
   return
  e=min(D,key=lambda i:(len(hyper[i]),i))
  for f in hyper[e]:
   yield from go(B|{f},[j for j in D if f not in hyper[j]],weight+size[f])
 all_min=set(go({n},[i for i in ds if n not in hyper[i]],1))
 expanded=set()
 for s in all_min:
  remaining=[i for i in ds if i not in s]
  def ext(t,r,w):
   if w*d>=n:return
   yield t
   for j,g in enumerate(r):
    yield from ext(t|{g},r[j+1:],w+size[g])
  for t in ext(s,remaining,sum(size[i] for i in s)):
   if t not in expanded:
    expanded.add(t)
    yield t
if __name__=='__main__':
 import sys
 d=int(sys.argv[1]); cnt=0
 for n in range(d,500):
  i=0
  for s in sets(d,n):
   B=[a for a in range(n) if gcd(a,n) in s]
   i+=1;cnt+=1
   r=find_cube(n,d,B)
   if not r:print('SUCCESS',d,n,s,B,flush=True);quit()
  if i:print('done',d,n,i,cnt,flush=True)
