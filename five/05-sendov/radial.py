"""Two rational sign certificates for a quantitative degree-nine Sendov bound.
Regenerates all coefficients and checks the polynomial identities symbolically.
"""
from fractions import Fraction
from math import comb
from pathlib import Path
import json
import sympy as S

u,t,v=S.symbols('u t v')
k=S.Rational(98,681)
T=1-k*u
A=1-u
C=9*T-8
h=1-5*u/6+u**2/14
d=t*(S.Rational(5,3)-u/7-(1-k)*t)
Y=(1-t)**2
D=Y+d

def integral(P):
    return sum(a/S.Integer(i+1) for (i,),a in S.Poly(P,t).terms())

def numerators():
    # Both unknowns are replaced by necessary bounds. The formula for d
    # uses (1-k)/T >= (1-k), and (1-h) / u = 5/6-u/14.
    assert S.cancel((1-u)/T-(1-(1-k)*u)) == S.cancel(-k*(1-k)*u**2/T)
    assert S.expand(1-2*h*t+(1-(1-k)*u)*t**2-(Y+d*u))==0
    # The endpoint of interpolation is computed with d held fixed.
    P0=(1-t)**7
    P1=S.Rational(7,2)*(1-t)**5*d
    P2=S.Rational(35,8)*(1-t)**3*d**2
    P3=D**3*(1+D)/2-P0-P1-P2
    J=S.expand(72*integral(t*(P0+P1*u+P2*u**2+P3*u**3)))
    W=1+8*A-C*h+(9*k-1)*u**4*(1-h)
    B=(1-h**2*(1+(1-k)*u))/16
    pol=S.cancel((T**4-integral((T*(A+2*h*u*t)+u**2*t**2)**4))/u**3)
    org=S.cancel((9*T**4-W-B-A*T**3*J)/u**2)
    assert S.degree(pol,u)==13 and S.degree(org,u)==9
    return J,pol,org

def certify(f,l,r):
    # u = (l+r*v)/(1+v); v>=0.  At the right endpoint use the top coefficient.
    n=S.degree(f,u)
    g=S.Poly(S.cancel((1+v)**n*f.subs(u,(l+r*v)/(1+v))),v,domain=S.QQ)
    assert g.degree()==n
    common,ints=g.clear_denoms(convert=True)
    assert common>0 and all(c>0 for c in ints.all_coeffs())
    assert S.expand(g.as_expr()-ints.as_expr()/common)==0
    assert S.cancel(f.subs(u,r)-g.LC())==0
    return dict(left=str(l),right=str(r),denominator=int(common),
                coefficients_low_first=[int(c) for c in ints.all_coeffs()[::-1]])

def replay(poly,record):
    # Second exact check uses Fraction at n+1 points. Degree is at most n on both sides.
    p=[Fraction(c) for c in S.Poly(poly,u).all_coeffs()[::-1]]
    q=record['coefficients_low_first']
    assert len(p)==len(q)
    a,b=map(Fraction,(record['left'],record['right']))
    for x in range(len(p)):
        v0=(a+x*b)/(1+x)
        lhs=sum(c*v0**i for i,c in enumerate(p))*(1+x)**(len(p)-1)
        rhs=Fraction(sum(c*x**i for i,c in enumerate(q)),record['denominator'])
        assert lhs==rhs and lhs>0

def main():
    assert S.Rational(1,9)<k<S.Rational(4,27) and 81*k<17
    J,pol,org=numerators()
    certificates=[]
    for name,f,l,r in [('polar',pol,0,1),('origin',org,0,S.Rational(1,2)),
                       ('origin',org,S.Rational(1,2),1)]:
        item=certify(f,l,r)
        replay(f,item)
        certificates.append(dict(name=name,**item))
        print(name,l,r,'degree',S.degree(f,u),'positive coefficients',
              len(item['coefficients_low_first']))
    out=dict(k=str(k),J=str(J),polar=str(pol),origin=str(org),certificates=certificates)
    Path('radial.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS')
if __name__=='__main__':main()
