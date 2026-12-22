from math import comb,factorial,log
from itertools import accumulate

def terms(m,alpha):
 t=m+2
 for g in range(2,m+1):
    p=alpha*2.**(1-g)
    A=[(0.,0.)]+[(float(comb(m,i) if i>1 else 1)*p**comb(i,2),comb(i,2)) for i in range(1,m+1)]
    vec=[(1.,0.)]+[(0.,0.)]*t
    for h in range(g):
        rem=t-g+1+h
        b=[[0.,0.] for i in range(t+1)]
        for a in range(h,rem):
            if vec[a][0]==0:continue
            for j in range(1,min(rem-a,m)+1):
                u,r=A[j];v,w=vec[a]
                b[a+j][0]+=u*v
                b[a+j][1]+=u*(r*v+w)
        vec=b
    for s in [0,1]:
        k=t-s-g
        if k==1:continue
        w=comb(t,k)*factorial(k)*(g+s)*3**((g+s-2)/2)
        yield (1+s)*vec[t-s][1]*w*comb(m,g)/(m*comb(m,2)),g,k

if __name__=='__main__':
 for m in range(35,48):
    beta=2*(m+2)*(.75)**((m-1)/2)
    print(m,round(beta,3))
    for a in (1.4,1.5,1.6,1.7,1.8):
        v=sorted(terms(m,a),reverse=True)
        print(a,round(sum(x for x,g,k in v)+beta+1/a,5),[(g,k,round(x,4)) for x,g,k in v[:2]])

