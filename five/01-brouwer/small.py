"""All small nonsplit graphs. Exact rational endpoints, no numerical eigensolver."""
from itertools import combinations
from pathlib import Path
import json, sys, subprocess
import sympy as sp
from certify import intervals,lap,x

def graph6(line,n):
    assert len(line)==1+(n*(n-1)//2+5)//6 and ord(line[0])==63+n
    bits=''.join(format(ord(c)-63,'06b') for c in line[1:])
    assert not int('0'+bits[n*(n-1)//2:],2)
    return hex(sum((int(bits[j*(j-1)//2+i])<<p) for p,(i,j) in enumerate(combinations(range(n),2))))

def split(n,code):
    # Try every bipartition. Empty parts are allowed.
    m=int(code,16)
    for clique,stable in test_masks[n]:
        if m&clique==clique and not (m&stable):
            return True
    return False

def induced(n,subset):
    return sum(1<<p for p,(i,j) in enumerate(combinations(range(n),2)) if subset>>i&1 and subset>>j&1)

test_masks={n:[(induced(n,s),induced(n,~s)) for s in range(1<<n)] for n in range(4,8)}
counts={4:11,5:34,6:156,7:1044}

def check(n,geng):
    codes=[graph6(line,n) for line in subprocess.check_output([geng,'-q',str(n)],text=True).splitlines()]
    assert len(set(codes))==len(codes)==counts[n]
    non=[code for code in codes if not split(n,code)]
    best=sp.oo
    for code in non:
        L=lap(n,code);m=int(code,16).bit_count()
        r=intervals(tuple(L.charpoly(x).all_coeffs()))
        assert len(r)==n
        ub=0
        for k,(_,b) in enumerate(r,1):
            ub+=b
            lo=m+k*(k+1)//2-ub
            assert lo>=sp.Rational(3,5),(n,k,code,lo)
            if lo<best:
                best=lo;w=(code,k)
    print(n,len(codes),len(non),float(best),w,flush=True)
    return dict(n=n,graphs=len(codes),nonsplit=len(non),D_lower=str(best),witness=w)

if __name__=='__main__':
    data=[check(n,sys.argv[1] if len(sys.argv)>1 else 'geng') for n in counts]
    Path('small.json').write_text(json.dumps(data,indent=2)+'\n')
