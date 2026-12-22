"""Check the exact generating functions and the derivatives in finite_balls.py."""
import sympy as sp

q, e, z, n = sp.symbols("q e z n", positive=True)
x = 1-q
geom = (1-e)/x


def neg_derivative(f):
    return q*f.diff(q)+n*e*f.diff(e)


u = neg_derivative(geom)
v = neg_derivative(u)
a = z*z + 2*z + 1+q
p = 1+q-e*a
inv = 1/z
r = 1-2*q*inv + q*(1+q)*(1-e)*inv**2
assert sp.cancel(x**3*(geom+2*u+v)-p.subs(z,n*x))==0
assert sp.cancel(x*(geom-2*u/n+v/n**2)-r.subs(z,n*x))==0


def d(f):
    return sp.cancel(-q*x*f.diff(q)+z*q*f.diff(z)-z*e*f.diff(e))


a1 = 2*z*q*(z+1)-q*x
a2 = 2*q*q*z*z-2*(z+1)*q*z*x+q*x*x
p1 = -q*x-e*(a1-z*a)
p2 = q*x*x-e*(a2-2*z*a1+z*z*a)
r1 = q*inv*(2+e*(1+q)-(1+3*q)*(1-e)*inv)
r2 = q*((3*q*q+8*q+1)*(1-e)*inv**2 - 2*(1+q+e*(1+3*q))*inv - e*(1+q))
for f, first, second in [(p,p1,p2), (r,r1,r2)]:
    assert sp.cancel(d(f)-first) == 0
    assert sp.cancel(d(d(f))-q*d(f)-second) == 0
j = sp.Symbol("j",positive=True,integer=True)
assert sp.summation(j**2*(j+1)**2*2**(1-j),(j,1,sp.oo)) == 416
print("Both generating functions, their four derivatives and the exact tail multiplier passed.")
