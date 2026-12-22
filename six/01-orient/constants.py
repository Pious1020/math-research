"""The rational inequalities in the large-order proof. No floating point."""
from fractions import Fraction as F
if not __debug__:raise RuntimeError('Assertions required')
n=512
p,q,r=F(3,4),F(7,8),F(5,6)
A=F(3*n,20)-2
assert 4*n/A<28 and F(5*n,2)/A<18 and 2*n/A<14
assert F(n,20)>18 and F(4*n,5)>22
assert n//10-2==49 and (3*n)//20-18==58
assert F(n+1,n)**20*p<1 and F(n+1,n)**8*r<1
assert n*n*p**49+28*27*q**58<1
assert n*n*r**(n//4-3)<1
for label,z in [('ordinary pairs',n*n*p**49),('poor pairs',28*27*q**58),('special ear',n*n*r**(n//4-3))]:
    print(label,'<',F(1+int(10**6*z),10**6))
print('PASS')
