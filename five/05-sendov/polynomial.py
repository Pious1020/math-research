"""Exact scalar separation calculation. Fractions, polynomial identities, no rounding."""
from sympy import symbols, integrate, factor, expand, binomial, Rational, Poly
u,t,v=symbols('u t v')
a2=1-u
polar=expand(integrate((a2+2*a2*u*t+u**2*t**2)**4,(t,0,1)))
print('polar loss at x=a',factor(1-polar))
print('polar after u=v/(1+v)',factor((1-polar).subs(u,v/(1+v))))
y=1-t
p=[expand(binomial(Rational(7,2),i)*y**(7-2*i)*(1-y**2)**i) for i in range(3)]
p.append(expand(1-sum(p)))
print('pointwise coefficients',list(map(factor,p)))
c=[72*integrate(t*x,(t,0,1)) for x in p]
print('integrated coefficients',c)
M=sum(b*u**i for i,b in enumerate(c))
gap=factor(1+7*u-u/16-a2*M)
print('origin margin at x=a',gap)
print('origin after u=v/(1+v)',factor(gap.subs(u,v/(1+v))))
print('Bernstein, scaled margin by interval')
for l,r in [(0,1),(0,Rational(1,2)),(Rational(1,2),1)]:
 print(l,r,factor((gap/u).subs(u,(l+r*v)/(1+v))))
