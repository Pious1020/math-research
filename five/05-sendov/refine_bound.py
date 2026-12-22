from check_bound import *
h=1-5*u/6
L=1-k
C=1-9*k*u
d=s.Rational(5,3)*t-L*t**2
D=(1-t)**2+d
P=(1-t)**7+s.Rational(7,2)*(1-t)**5*d*u+s.Rational(35,8)*(1-t)**3*d**2*u**2
P+=u**3*(D**3*(1+D)/2-P.subs(u,1))
J=s.factor(72*s.integrate(t*P,(t,0,1)))
fp=s.factor((T**4-s.integrate((T*(A+2*h*u*t)+u**2*t**2)**4,(t,0,1)))/u**3)
fo=s.factor((9*T**4-(1+8*A-C*h)-C**2*(1-h**2)/16-A*T**3*J)/u)
if __name__=='__main__':
 print('J',J)
 for f in [fp,fo]:
  for q in [s.Rational(1,9),s.Rational(1,8),s.Rational(1,7),s.Rational(1,6),s.Rational(1,5)]:
   z=np.linspace(0,1,1001);y=s.lambdify(u,f.subs(k,q))(z)
   print(q,np.min(y),z[np.argmin(y)],bern(f.subs(k,q)))
