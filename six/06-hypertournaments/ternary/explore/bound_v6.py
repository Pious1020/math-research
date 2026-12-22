from math import comb,factorial
from itertools import accumulate
from prob import pats

def cr(m,s,g,alpha):
 t=m+2
 k=t-s-g
 result=0
 for b in pats(t-s,g,m):
  n=factorial(g)
  for j in set(b):n//=factorial(b.count(j))
  h=b.count(2)
  P=sum(comb(i,2) for i in b)
  v=1
  for i in b:
   if i>1:v*=comb(m,i)
  labels=factorial(t)//factorial(t-k)*(g+s)*3**((g+s-2)/2)
  if h:
   hmax=2*k+h
   w=factorial(hmax)//factorial(2*k)*(2-s)**h*factorial(t-2*h)//factorial(t-2*h-(k-h))*3**(max(0,g+s-h-1)/2)
   labels=min(labels,w*(0.32 if h==2 and k==2 else 1))
  if h:
   # Twin graph has degree at most two. ordered matchings count
   orderbound=comb(t-h,h) # crude
   w=orderbound*(2-s)**h*factorial(t-2*h)//factorial(t-2*h-(k-h))*(g+s)*3**((g+s-2)/2)
   labels=min(labels,w)
  # Also bound via internal isomorphisms
  w=factorial(t)
  for i in b:
   if i>1:w=w/factorial(i)*i*3**((i-2)/2)
  labels=min(labels,w)
  anchor= t*n*3**((g-1)/2)
  for i in b:
   if i>1: anchor*= (1 if i==2 else 3**((i-1)/2)) if s else i*3**((i-2)/2)
  if s: anchor*=3**(-0.5*(len(set(b))-1+b.count(2)%2*0)) # orbit refinement
  labels=min(labels,anchor)
  # When using an ordinary row as pivot for s=0, the count decreases by n_i/g
  if not s: labels=min(labels,anchor*min(b.count(x) for x in set(b))/g/(3**0.5))
  result+=v*n*labels*P*(alpha*2**(1-g))**P
 return result*comb(m,g)*(1+s)/(m*comb(m,2))

def total(m,alpha):
 return [(cr(m,s,g,alpha),g,s) for s in (0,1) for g in range(2,m+1-s)]

if __name__=='__main__':
 for m in range(18,30):
    beta=4.31*(.75)**((m-1)/2)
    a=1/(1-beta-.02)
    v=sorted(total(m,a),reverse=True)
    print(m,round(beta,4),round(a,3),[(g,s,'%.3g'%x) for x,g,s in v[:3]],'sum: %.4g'%sum(x for x,g,s in v),flush=True)

