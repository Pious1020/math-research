"""Independent exact algebra and consistency checks for critical-points.md."""
from pathlib import Path
import re, ast
import sympy as sp

here=Path(__file__).parent
s,t,u,E=sp.symbols("s t u E")
g=1/(2*sp.sinh(t/2))
a=t**3*sp.diff(1/(sp.exp(t)-1),t,2)
# Build tails directly from sums of (N +- ell)^2.
def series(f):
    return sp.series(f,t,0,4).removeO().expand()
A,B,C,D=map(series,[a,t*g,-t*t*sp.diff(g,t),t**3*sp.diff(g,t,2)])
assert (A,B,C,D)==(2,1-t*t/24,1+t*t/24,2)
reps=[A-E*(s*s*B+2*s*C+D),s*s*B-2*s*C+D-E*A]
rs=[2-E*(s*s+2*s+2),s*s-2*s+2-2*E]
qs=[E*s**3*(s-2),-s**3*(s+2)]
d=lambda x: (sp.diff(x,s)-E*sp.diff(x,E)).expand()
for r,q,expr in zip(rs,qs,reps):
    assert sp.expand(expr-r-t*t*q/(24*s*s))==0
assert d(qs[0])==sp.expand(E*s*s*(-s*s+6*s-6))
assert d(d(qs[0]))==sp.expand(E*s*(s**3-10*s*s+24*s-12))
assert d(qs[1])==sp.expand(-s*s*(4*s+6))
assert d(d(qs[1]))==sp.expand(-12*s*(s+1))
r0,q0=rs[1].subs(E,0),qs[1].subs(E,0)
b,w=1-2*u+2*u**2,1+2*u+6*u**2
r=(3+s*s*sp.diff(sp.log(r0),s,2)).subs(s,1/u)
f=-sp.diff(q0/r0,s,2).subs(s,1/u)/2
assert sp.cancel(r-3-(4*u-2)/b**2)==0
assert sp.cancel(f-(2*u**2+2*u-1)*(12*u**3-12*u**2+4*u-1)/b**3)==0
assert sp.cancel((r-1)*b**2/u -(-4+16*u-16*u**2+8*u**3))==0
coeff=sp.Poly(sp.cancel((w**2*r-f**2)*b**6/u**3),u).all_coeffs()
loops=[node for node in ast.walk(ast.parse((here/'certify.py').read_text()))
       if isinstance(node,ast.For) and isinstance(node.iter,ast.Tuple) and len(node.iter.elts)==14]
assert len(loops)==1 and tuple(coeff)==ast.literal_eval(loops[0].iter)
assert sp.series(-f/24/sp.sqrt(r),u,0,3).removeO().expand()==(-w/24).expand()
print("Passed exact moving endpoints, derivatives, rationalized tails and subtractions.")

def prefixes(path):
    return [(int(a),int(b)) for a,b in re.findall(
        r'strict bounds: (-?\d+) < 10\^(\d+) \* constant_[02] <',path.read_text())]
first,second=map(prefixes,[here/'certify.log',here/'second_run.log'])
assert len(first)==len(second)==2
for (a,k),(b,j) in zip(first,second):
    assert k>j and a//10**(k-j)==b
printed=re.findall(r'[KL] = (-?)0\.(\d+)\.\.\.',(here/'critical-points.md').read_text())
assert len(printed)==2
for (a,k),(sign,digits) in zip(first,printed):
    assert len(digits)==k
    assert int(sign+digits)==a+(a<0)
print("Verified agreement of interval runs and both 100-digit prefixes in the note.")
