"""Exact resultant circuit for centered monic polynomials of degree 12.
The root at zero is imposed by the 11th derivative after centering.
The Sylvester determinants below encode the Hasse resultants.
"""
import json,math,random
from pathlib import Path
import sympy as s
x=s.Symbol('x')
c=(s.Integer(0),*s.symbols('c1:11'),s.Integer(0),s.Integer(1))
P=sum(a*x**i for i,a in enumerate(c))
def hasse(k):
    return sum(c[i]*math.comb(i,k)*x**(i-k) for i in range(k,13))

def circuit():
    rm=[]
    for k in range(1,12):
        deg=12-k
        # Sylvester matrix in decreasing powers. Formal padding is safe since P is monic.
        rows=[]
        for f,num in [(P,deg),(hasse(k),12)]:
            co=s.Poly(f,x).all_coeffs()
            for j in range(num):
                rows.append([0]*j+co+[0]*(12+deg-j-len(co)))
        M=s.Matrix(rows);assert M.rows==M.cols==12+deg
        rm.append(M)
    return rm

def check():
    rng=random.Random(83091)
    mat=circuit()
    out={'P':str(P),'variables':list(map(str,c[1:11])),'equations':[]}
    for k,M in enumerate(mat,1):
        assert s.expand(s.diff(P,x,k)-math.factorial(k)*hasse(k))==0
        out['equations'].append(dict(k=k,hasse=str(hasse(k)),ordinary_factor=str(math.factorial(k)**12),
            sylvester=[[str(v) for v in row] for row in M.tolist()]))
    Path('system.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    tests=0
    for j in range(6):
        co={ci:rng.randrange(-6,7) for ci in c[1:11]}
        f=P.xreplace(co)
        for k,M in enumerate(mat,1):
            h=hasse(k).xreplace(co)
            v=s.resultant(f,h,x)
            assert s.resultant(f,s.diff(f,x,k),x)==math.factorial(k)**12*v
            assert M.xreplace(co).det(method='domain-ge')==v
            for p in [5,7,11,13,17,19]:
                a=s.Poly(f,x,modulus=p);b=s.Poly(h,x,modulus=p)
                assert (v%p==0)==(a.gcd(b).degree()>0)
                tests+=1
    print(P,flush=True)
    print('exact integer and finite-field comparisons',tests,flush=True)
    for k in [11,10,9,8]:
        r=s.Poly(s.resultant(P,hasse(k),x),*c[1:11])
        Path(f'R{k}.txt').write_text(str(r.as_expr())+'\n')
        print('R',k,'terms',len(r.terms()),flush=True)
if __name__=='__main__':check()
