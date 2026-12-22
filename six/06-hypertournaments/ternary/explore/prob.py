from math import comb, factorial, log2, exp, prod
from itertools import combinations
from functools import cache

def pats(n,g,m=None):
 if g==0:
  if not n: yield ()
  return
 if m is None:m=n
 if n>g*m or n<g:return
 for b in range(1,min(m,n-g+1)+1):
  for tail in pats(n-b,g-1,b):yield (b,)+tail

def coarse(m,s,g,cond=1,improved=False):
 t=m+2;k=t-s-g
 # possible missing groups, repeated groups, and inner subsets
 # use crude bound on distribution or enumerate all partitions
 F=0
 for b in pats(t-s,g,m):
  v=factorial(g)//prod(factorial(b.count(x)) for x in set(b))
  u=prod(comb(m,x) for x in b if x>1)
  P=sum(comb(x,2) for x in b)
  aut=g*3**((g-2)/2) # or n choices for side?
  # top restriction has g+s vertices, automorphism group fixes no chosen vertex
  w=comb(t,k)*factorial(k)*(g+s)*3**((g+s-2)/2)
  # anchor repeated block, account for other chosen vertices
  if improved and b.count(2)>0:
   h=b.count(2)
   w=min(w,(t*(1 if s else 2))**h*prod(t-i for i in range(k-h))*3**((g+s-h-1)/2))
  F+=v*u*w*(cond*2**(1-g))**P
 return comb(m,g)*F

def show(m):
 t=m+2
 beta=2*t*(.75**.5)**(m-1)
 cond=1/(1-beta) if beta<1 else float('inf')
 print(m,"beta",round(beta,4),"triple",['%.4g'%coarse(m,s,t-s-2,cond,True) for s in (0,1)], "k3",['%.4g'%coarse(m,s,t-s-3,cond,True) for s in (0,1)])
if __name__=='__main__':
 for m in range(30,47):show(m)
