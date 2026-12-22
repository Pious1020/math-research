from check_bound import *
g,l=s.symbols('g l')
d=g*t-l*t**2
D=(1-t)**2+d
P=(1-t)**7+s.Rational(7,2)*(1-t)**5*d*u+s.Rational(35,8)*(1-t)**3*d**2*u**2
P+=u**3*(D**3*(1+D)/2-P.subs(u,1))
J=s.factor(72*s.integrate(t*P,(t,0,1)))
P0=s.integrate((T*(A+2*x*u*t)+u**2*t**2)**4,(t,0,1))
def gaps(c,e,Ltype=0):
 a=1-c*u
 b=1-9*c*u
 h=1-s.Rational(5,6)*u+e*u**2
 pol=s.cancel((a**4-P0.subs({k:c,x:h}))/u**3)
 L=(1-c)/a if Ltype else (1-c)
 W=1+8*A-b*h+(9*c-1)*u**4*(1-h)
 Im=(1-h**2*(1+(1-c)*u))/16
 J0=J.subs({g:s.Rational(5,3)-2*e*u,l:L})
 org=s.cancel((9*a**4-W-Im-A*a**3*J0)*(a if Ltype else 1)/u)
 return pol,org
def examine(c,e,Ltype):
 pol,org=gaps(c,e,Ltype)
 print(c,e,Ltype,end=' ')
 for f in [pol,org]:
  z=np.linspace(0,1,1001);y=s.lambdify(u,f)(z)
  print(np.min(y),z[np.argmin(y)],all(v>=0 for v in bern(f)),end=' ')
 print()
if __name__=='__main__':
 for e in [s.Rational(1,16),s.Rational(1,10),s.Rational(1,8),s.Rational(1,6),s.Rational(1,5)]:
  examine(s.Rational(1,7),e,0)
