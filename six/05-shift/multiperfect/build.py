"""Discovery from Flammenkamp's mpn.gz of 2022-12-31. See proof.md.

Pass the downloaded gzip file as the only argument. The generated certificate
is self-contained and can be checked with no third-party code or database.
"""
from functools import cache
import csv
import gzip
import json
import sys
from collections import defaultdict
from math import prod, gcd
from pathlib import Path
from flint import fmpz
from lucas import check_large

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT))
from regular import compatible, sigma


@cache
def small(p):
    if p<10000:return
    factors=[(int(q),int(e)) for q,e in fmpz(p-1).factor()]
    for q,e in factors:small(q)
    for a in range(2,100000):
        if pow(a,p-1,p)==1 and all(gcd(pow(a,(p-1)//q,p)-1,p)==1 for q,e in factors):
            smallcert[p]=a,factors
            return
    raise ValueError(('no witness',p))


def factor(a):
    return {int(p):int(e) for p,e in fmpz(a).factor()}


def minus_one(b,fac,A):
    f=fac.copy()
    for q,e in factor(A).items():
        f[q]-=e
        if f[q]==0:del f[q]
    N=b//A-1
    for P in range(1,2048):
        if fmpz(P*P+4).jacobi(N)==-1 and check_large(N,f,P):
            return P
    raise ValueError(('Lucas witness',N))


def candidates(file):
    for record in gzip.open(file):
        r=record.decode('latin1').split('|')
        m=ord(r[0])-96
        if m<3:continue
        fac={int(e.split('^')[0]):int((e.split('^')+['1'])[1]) for e in r[6].split('.')}
        b=prod(p**e for p,e in fac.items())
        assert prod((p**(e+1)-1)//(p-1) for p,e in fac.items())==m*b
        yield m,b,fac


if __name__=='__main__':
    if not __debug__:raise ValueError('Use assertions')
    smallcert={}
    data=list(candidates(sys.argv[1]))
    base={(int(r['h']),int(r['k'])) for r in csv.DictReader((ROOT/'families.csv').open())}
    choices=defaultdict(list)
    for i,(m,b,fac) in enumerate(data):
        for a in list(range(1,65))+[496,8128]:
            k,r=divmod(m*a,sigma(a))
            if r or k>6 and a!=1:continue
            g=gcd(a,b)
            for h in range(g,65 if k<=6 else 2,g):
                if (h,k) in base and h!=1:continue
                if compatible(a,b,h):choices[h,k].append((a,i))
    records=[]
    for (h,k),alts in sorted(choices.items()):
        if h==1 and k<=2:continue
        witness=None
        a,i=alts[0]
        for c,j in alts:
            m,b,fac=data[j]
            if b.bit_length()>4000:break
            if c!=h or b%c or gcd(c,b//c-1)!=1:continue
            if fmpz(b//c-1).is_probable_prime():
                witness=minus_one(b,fac,c)
                a,i=c,j
                break
        m,b,fac=data[i]
        for p in fac:small(p)
        print('h k',h,k,'A',a,'digits',len(str(b)),'P',witness,flush=True)
        records.append(dict(h=h,k=k,A=a,m=m,factors=sorted(fac.items()),P=witness))
    (HERE/'witnesses.json').write_text(json.dumps(dict(table=smallcert,records=records),
                                                separators=(',',':'))+'\n')

