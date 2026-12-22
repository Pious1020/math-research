"""Merge the fixed-factor search, reuse pairs across shifts and find actual examples.

    sonnet-coverage/venv/bin/python extend.py

Only used for discovery. The output is checked separately in verify_families.py.
"""
from pathlib import Path
from math import gcd, log, prod
import csv
import json
import os
import time

import numpy as np
from flint import fmpz
from regular import admissible, compatible, forms, tests
from certify import sigma

ROOT=Path(__file__).resolve().parent
P=ROOT/'sonnet-coverage'
OUT=ROOT/'families.csv'
FIELDS='h k A B t n P1_m P1_c P2_m P2_c Q1_m Q1_c Q2_m Q2_c'.split()
PRIMES=[i for i in range(2,5000) if fmpz(i).is_prime()]


def row(h,k,A,B,L,t):
    tests(A,B,h,L)
    assert A*sigma(B)==k*B*sigma(A) and compatible(A,B,h)
    p,q,r,s=[m*t+v for m,v in L]
    assert min(p,q,r,s)>1 and len({p,q,r,s})==4 and gcd(p*q*r*s,A*B)==1
    assert all(fmpz(x).is_prime() for x in (p,q,r,s))
    assert A*p*q+h==B*r*s and sigma(B)*(r+1)*(s+1)==k*sigma(A)*(p+1)*(q+1)
    return (h,k,A,B,t,A*p*q,*(i for line in L for i in line))


def known():
    result={}
    def add(r):
        if r[:2] not in result or r[5]<result[r[:2]][5]:
            result[r[:2]]=r
    for filename in sorted((ROOT/'sonnet/out').glob('explicit_*.json')):
        for v in json.loads(filename.read_text()):
            if not v.get('hits'):continue
            a,b,h,k=[int(v[key]) for key in ('A','B','h','k')]
            L=[tuple(map(int,x)) for x in v['forms']]
            if not admissible(L):continue
            w=v['hits'][0]
            r=row(h,k,a,b,L,w['s'])
            assert int(w['n'])==r[5]
            add(r)
    for v in json.loads((P/'explicit_need.json').read_text()).values():
        a,b,h,k=[int(v[key]) for key in ('A','B','h','k')]
        L=[tuple(map(int,x)) for x in v['forms']]
        r=row(h,k,a,b,L,v['t'])
        assert int(v['n'])==r[5]
        add(r)
    if OUT.exists():
        for vals in list(csv.reader(OUT.open()))[1:]:
            x=tuple(map(int,vals))
            assert row(*x[:4],list(zip(x[6::2],x[7::2])),x[4])==x
            add(x)
    return result


def library():
    pairs=set()
    for fname in sorted(P.glob('ilp_*.json')):
        for cell,v in json.loads(fname.read_text()).items():
            if v[0]!='ok':continue
            h,k=map(int,cell.split(','))
            a,b=map(int,v[1:])
            assert a*sigma(b)==k*b*sigma(a) and compatible(a,b,h)
            pairs.add((a,b,k))
    for x in csv.DictReader((ROOT/'regular.csv').open()):
        pairs.add(tuple(int(x[key]) for key in ('A','B','k')))
    if (ROOT/'extra_cores.csv').exists():
        for x in csv.DictReader((ROOT/'extra_cores.csv').open()):
            pairs.add(tuple(int(x[key]) for key in ('A','B','k')))
    cand={}
    for a,b,k in sorted(pairs,key=lambda p:(p[0]*p[1],p)):
        assert a*sigma(b)==k*b*sigma(a)
        for h in range(1,65):
            if compatible(a,b,h):
                cand.setdefault((h,k),[]).append((a,b))
    return cand


def sieve(L,start,end):
    roots=[]
    for p in PRIMES:
        for r in {(-v*pow(m,-1,p))%p for m,v in L if m%p}:
            roots.append((p,r))
    # Test the shorter numbers first.
    M=sorted(L)
    for a in range(start,end,1<<20):
        ok=np.ones(min(end-a,1<<20),dtype=bool)
        for p,r in roots:
            ok[(r-a)%p::p]=False
        for j in np.flatnonzero(ok):
            t=a+int(j)
            if all(fmpz(m*t+v).is_probable_prime() for m,v in M):
                if all(fmpz(m*t+v).is_prime() for m,v in M):
                    return t


def score(L):
    # Approximate local density for selecting the initial form only.
    z=prod(log(1000000*m+v) for m,v in L)
    for p in PRIMES[:28]:
        count=len({(-v*pow(m,-1,p))%p for m,v in L if m%p})
        z*=p/(p-count)
    return z


def find(h,k,options):
    ranked=[]
    for A,B in options[:3]:
        for c in range(2,190):
            try:L=forms(A,B,h,c)
            except ValueError:continue
            if admissible(L):ranked.append((score(L),A,B,L))
        if not ranked:
            L=forms(A,B,h)
            ranked.append((score(L),A,B,L))
    ranked=sorted(set(ranked))[:3]
    for start,end in ((1,2**21),(2**21,2**24),(2**24,2**27),(2**27,2**30)):
        for _,A,B,L in ranked:
            t=sieve(L,max(start,2+max((5000-v)//m for m,v in L)),end)
            if t is not None:
                return row(h,k,A,B,L,t)
    raise ValueError((h,k))


def save(data):
    tmp=OUT.with_suffix('.part')
    with tmp.open('w') as stream:
        w=csv.writer(stream,lineterminator='\n')
        w.writerow(FIELDS)
        for key in sorted(data,key=lambda c:c[::-1]):w.writerow(data[key])
    os.replace(tmp,OUT)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    data=known()
    cand=library()
    print('library',len(cand),'known examples',len(data),flush=True)
    save(data)
    pending=sorted(set(cand)-set(data),key=lambda hk:(prod(cand[hk][0]),hk))
    for i,(h,k) in enumerate(pending,1):
        start=time.monotonic()
        r=find(h,k,cand[h,k])
        data[h,k]=r
        save(data)
        print(i,'of',len(pending),'h',h,'k',k,'t',r[4],'digits',len(str(r[5])),
              'seconds',round(time.monotonic()-start,2),flush=True)
    print('certified',len(data))

