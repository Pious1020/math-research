from refine_bound import *
def gap(c):
    a=1-c*u
    b=1-9*c*u
    # beta <= (1-t)^2 + u * t (5/3-Lt), L = (1-c)/a.
    L=(1-c)/a
    W=1+8*A-b*h+(9*c-1)*u*(1-h)
    Im=(1-h**2*(1+(1-c)*u))/16
    return s.factor((9*a**4-W-Im-A*a**3*J.subs(k,1-L))*a/u)
if __name__=='__main__':
 for q in [s.Rational(1,9),s.Rational(1,8),s.Rational(1,7),s.Rational(18,125),s.Rational(13,90),s.Rational(3,20)]:
   g=gap(q)
   z=np.linspace(0,1,1001);y=s.lambdify(u,g)(z)
   print(q,np.min(y),z[np.argmin(y)],bern(g))
