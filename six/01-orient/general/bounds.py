"""Exact arithmetic for the large-core estimates. s=n/d>=32d, d>=5."""
from fractions import Fraction as F

s = 160
assert F(2,3)-F(1,32) >= F(63,100)
assert F(63,100)-F(3,32)/F(63,100) > F(12,25)
assert 6/F(63,100) < 10
# Group s in [160+3j,163+3j). Round exponents down.
def check():
    A = F((s+3)**4, 32**2)*F(3,4)**49
    B = F(100*(s+3)**2, 32**2)*F(7,8)**72
    assert A+B < 1
    assert F(s+6,s+3)**4*F(3,4) < 1
    assert F(s+6,s+3)**2*F(7,8) < 1
    assert F((s+3)**2,32)*F(1,2)**(s//2) < 1
    assert F(s+6,s+3)**2 < 2
    print("First three-unit interval, rounded failure bound", float(A+B))
    # Poor-endpoint bound without using asymptotic notation
    assert 1-F(1,100)-F(1,15)+F(19,5)*F(63,100)-F(27,100) > 2
    assert 2*(1-F(1,100)-F(1,15))-F(4,800) > 1+F(8,160)
    assert F(32,3)-1-F(4,5)>8
    print("All exact estimates passed")

if __name__ == "__main__":
    check()
