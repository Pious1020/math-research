from itertools import product
from anchor_test import powp
T=tuple((i,j-2*k,k) for i,j,k in product(range(4),range(3),range(2)) if (i,j)!=(0,2*k))
def reps(p,n,m):
 ans={}
 for x,z in product(range(p**(n+1)),repeat=2):
    if p==2 and (x%2==0 or z%8!=0):continue
    v=tuple(powp(i*x+j*z+k*p**m,p,n) for i,j,k in T)
    if all(v):ans[v]=x,z
 return [(k,v) for k,v in ans.items() if p==2 or not any(all(a>=b for a,b in zip(k,z)) and z!=k for z in ans)]
def get(p,n):return {i:reps(p,n,i) for i in range({2:3,3:1,5:0}[p],n+2)}
def build():
 d2,d3,d5=get(2,5),get(3,2),get(5,1)
 L0={1,2,3,5,6,8,9,16}
 best=set()
 for a,b,c in product(d2,d3,d5):
    M={}
    for (U,u),(V,v),(W,w) in product(d2[a],d3[b],d5[c]):
        S=frozenset(i*j*k for i,j,k in zip(U,V,W))
        if 4 in S:continue
        M[S]=u,v,w
    if not M:
        print('NO',a,b,c);continue
    S=min(M,key=lambda s:(len(s-L0-best),max(s),sum(s)))
    best.update(S)
    print(a,b,c,sorted(S),M[S])
 print('L',sorted(L0|best))
if __name__=='__main__':build()
