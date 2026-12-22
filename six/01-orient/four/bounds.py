"""Rational checks in large.md. Affine margins have positive slope."""
from fractions import Fraction as Q

n = Q(512)
a = 3*n/20-3
assert n*2**6 < 2**(n//4)
assert Q(513, 512)**4 < 2
assert Q(513, 512)**20 * Q(3, 4) < 1
assert 9*n/4 < 16*a
assert 2*(9*n/4) < 33*a
assert n/10-2 >= 49 and 3*n/20-21 >= 55
failure = n*n*Q(3, 4)**49+32*31*Q(7, 8)**55
assert failure < 1
assert n-2-2-n/10+5*a-21 > 3*n/2
assert 2*(n-2-2-n/10)-4 > n+8
assert 21*n/20-8 > n+8
print("At n = 512 the rounded upper bound on failure is", failure, float(failure))
print("All monotonicity and counting checks passed")
