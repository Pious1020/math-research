#!/usr/bin/env python3
"""extra (A,B) pairs with B a known multiperfect number (OEIS A046060 5-perfect, A046061 6-perfect), A<=20000
   with k*sigma(A) = m*A, for k=2..5 (m>k).  Exact integer test."""
import re
from sympy import divisor_sigma
def load(f):
    txt=open(f).read()
    return [int(x) for x in re.findall(r'\d{6,}', ' '.join(l.split(' ',2)[2] for l in txt.splitlines() if l.startswith(('%S','%T','%U'))))]
M5=load('dl/oeis/A046060.txt'); M6=load('dl/oeis/A046061.txt')
sa={A:int(divisor_sigma(A)) for A in range(1,20001)}
for K in (2,3,4,5):
    out=[]
    for m,L in ((5,M5),(6,M6)):
        if m<=K: continue
        As=[A for A in sa if K*sa[A]==m*A]
        for B in L:
            assert int(divisor_sigma(B))==m*B      # exact multiperfect check
            for A in As: out.append((A,B))
    open('out/extra_pairs_k%d.txt'%K,'w').write('\n'.join('%d %d'%p for p in out)+'\n')
    print("K=%d extra pairs: %d  (A values: %s)"%(K,len(out),sorted({a for a,b in out})[:12]))
