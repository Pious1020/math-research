"""Prove disk containment and distance brackets for nearby rational witnesses.

Numerical guesses are auxiliary.  The final disjoint Rouche disks are checked
using Gaussian integers throughout, with no trusted polynomial root finder.
"""
from math import isqrt
from pathlib import Path
from fractions import Fraction
import json
import mpmath as mp

digits=50
M=10**digits
R=10**(digits-26)

def add(a,b):return (a[0]+b[0],a[1]+b[1])
def sub(a,b):return (a[0]-b[0],a[1]-b[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def sq(a):return a[0]**2+a[1]**2
def inf(a):return max(map(abs,a))
def one(a):return sum(map(abs,a))
def pair(z):return (int(mp.re(z)),int(mp.im(z)))

def gauss_coeffs(Z,w):
    # Ascending coefficients of d/dt product(t+w-Z_j).
    f=[(1,0)]
    for z in Z:
        d=sub(w,z)
        f=[add(a,mul(d,b)) for a,b in zip([(0,0)]+f,f+[(0,0)])]
    return [(i*b[0],i*b[1]) for i,b in enumerate(f) if i]

def generate(record):
    mp.mp.dps=100
    x=record['best']['x']
    a=Fraction(str(x[0]))
    assert M%a.denominator==0
    roots=[(a.numerator*(M//a.denominator),0)]
    for r,phi in zip(x[1:9],x[9:17]):
        roots.append(pair(M*min(1,mp.mpf(str(r)))*mp.exp(mp.j*mp.mpf(str(phi)))))
    # round toward zero in each coordinate so even unit roots stay in the disk
    zz=[mp.mpc(*z)/M for z in roots]
    critical=[]
    for b,c in record['best']['critical']:
        w=mp.mpc(b,c)
        for _ in range(40):
            inv=[1/(w-z) for z in zz]
            diff=sum(inv)/sum(l*l for l in inv)
            w+=diff
            if abs(diff)<mp.mpf('1e-80'):break
        critical.append(pair(w*M))
    return dict(seed=record['seed'],a=record['a'],roots=roots,critical=critical)

def certify(cert):
    Z=cert['roots'];W=cert['critical']
    assert len(Z)==9 and len(W)==8
    assert all(isinstance(n,int) for z in Z+W for n in z)
    assert all(sq(z)<=M*M for z in Z)
    assert Z[0][1]==0
    if cert['a'] is not None:assert Fraction(Z[0][0],M)==Fraction(str(cert['a']))
    for i,w in enumerate(W):
        assert all(sq(sub(w,v))>4*R**2 for v in W[:i])
        c=gauss_coeffs(Z,w)
        assert inf(c[1])*R > sum(one(b)*R**j for j,b in enumerate(c) if j!=1)
    d=min(isqrt(sq(sub(w,Z[0]))) for w in W)
    assert d>R and d+1+R<M
    return [d-R,d+1+R]

def main():
    results=[]
    for row in map(json.loads,Path('batch.jsonl').read_text().splitlines()):
        cert=generate(row); cert['interval_numerators']=certify(cert);results.append(cert)
    out=dict(denominator=M,critical_radius_numerator=R,results=results)
    Path('certificates.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    data=json.loads(Path('certificates.json').read_text())
    for cert in data['results']:assert certify(cert)==cert['interval_numerators']
    best=max(results,key=lambda c:c['interval_numerators'][0])
    print(len(results),'rational configurations,',8*len(results),'disjoint-disk tests')
    print('best among these',best['a'],best['seed'])
    print('nearest distance lies between',*[mp.nstr(mp.mpf(v)/M,33) for v in best['interval_numerators']])
    print('PASS')
if __name__=='__main__':main()
