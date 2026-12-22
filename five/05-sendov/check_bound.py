import sympy as s
import numpy as np
x,u,t,k,v=s.symbols('x u t k v', real=True)
A=1-u
T=1-k*u
U=(1-k)*u/T
M=lambda y: 1+s.Rational(5,2)*y+s.Rational(41,8)*y**2+s.Rational(219,8)*y**3
polar=s.factor((T**4-s.integrate((T*A+2*A*u*t+u**2*t**2)**4,(t,0,1)))/u**2)
origin=s.factor((T**4*(9-(1-U)*M(U))-u-8*(1-U)-U/16)*T/u)
def examine(p):
 print(s.factor(p))
 for q in [.025,.04,.05,.06,.075,.08,.09,.1,.11]:
  z=np.linspace(0,1,1001);y=s.lambdify(u,p.subs(k,q))(z)
  print(q,np.min(y),z[np.argmin(y)])
def bern(p,a=0,b=1):
 d=s.degree(p,u)
 return s.Poly(s.cancel(p.subs(u,(a+b*v)/(1+v))*(1+v)**d),v).clear_denoms(convert=True)[1].primitive()[1].all_coeffs()[::-1]
if __name__=='__main__':
 for f in [polar,origin]:examine(f);print(bern(f.subs(k,s.Rational(1,20))))
