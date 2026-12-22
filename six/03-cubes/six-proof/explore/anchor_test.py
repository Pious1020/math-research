from collections import Counter
from itertools import product
def forms(k):
 return sorted(set((i-j-r,j+r+2*r*(k-1)) for i,j,r in product(range(4),range(3),range(2)) if i!=j+r))
def powp(x,p,t):
 if x%p**(t+1)==0:return 0
 a=1
 while x%p==0:x//=p;a*=p
 return a
def reps(T,p,m,n):
 # representatives of X component when v(Y)=m, cutoff n
 ans={}
 for a in range(p**(n+1)):
    v=tuple(powp(i*a+j*p**m,p,n) for i,j in T)
    if all(v):ans[v]=a
 return [(k,v) for k,v in ans.items() if p==2 or not any(all(a>=b for a,b in zip(k,z)) and z!=k for z in ans)]
def possibilities(k,v3,v5):
 T=forms(k)
 for (U,u),(V,v),(W,w) in product(reps(T,2,1,5),reps(T,3,v3,2),reps(T,5,v5,2)):
    if not u%2 or 4 in U:continue
    S=frozenset(a*b*c for a,b,c in zip(U,V,W))
    yield S,(u,v,w)
def sortkey(S):return (max(S),len(S),sum(S))
if __name__=='__main__':
 for k in (1,21):
  for i,j in product(range(4),range(4)):
   T=list(possibilities(k,i,j))
   if i==j==0:continue
   if not T:print('NO',k,i,j);continue
   S,x=min(T,key=lambda z:sortkey(z[0]))
   print(k,i,j,sorted(S),x,len(T))
