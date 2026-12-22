"""Rational arithmetic checks for the linear order bound."""
from fractions import Fraction as Q

n = 512
assert (Q(3,16) - Q(1,2)*Q(8,35)*(Q(8,35)+Q(1,n)) - Q(1,n*n)) > Q(1,7)
assert Q(9,8)*(7-Q(9,8)) > 7-Q(1,2)
assert Q(4,9)-Q(1,7) > Q(1,4)
for a in range(13,17):
    assert Q(19,3)*(a-1) >= (a-2)*(a-3)//2+4
assert 7*n < 30*(n//4-7)
assert Q(2*n, n-8) < Q(21,10)
assert Q(n,4)-8-37*Q(21,10) > 42
assert n < 2**41
assert Q(3,20)-Q(9,n)>Q(13,100)
assert Q(5,2)/Q(13,100)<20 and Q(3,2)/Q(13,100)<12
assert Q(3,20)*n>76
assert Q(n,20)-12>10
assert Q(513,512)**20*Q(3,4)<1
assert Q(513,512)**8*Q(7,8)<1
assert Q(513,512)**4<2
u = n*n*(Q(3,4)**(n//10) + Q(7,8)**(n//4-29))
v = n*n*Q(3,4)**(n//10-4) + 36*Q(7,8)**(3*n//20-25)
assert max(u,v)<1
print('t = d-3 union bound at 512, rounded up', float(u))
print('t = d-2 union bound at 512, rounded up', float(v))
print('All checks passed')
