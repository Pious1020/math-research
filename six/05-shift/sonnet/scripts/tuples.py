#!/usr/bin/env python3
"""
Four-prime identity search.
  n   = A * P1 * P2,      P1 = a1*u - 1,  P2 = a2*w - 1
  n+h = B * Q1 * Q2,      Q1 = b1*u - 1,  Q2 = b2*w - 1
Identity (polynomial in the line parameter s) holds iff
   A*a1*a2 = B*b1*b2           (leading terms)      [E1]
   beta*u + gamma*w = delta,   beta = A*a1 - B*b1, gamma = A*a2 - B*b2, delta = h + A - B   [E2]
and then (all four primes, large, coprime to A*B)
   sigma(n+h) = sigma(B)(Q1+1)(Q2+1) = sigma(B) b1 b2 u w ,  sigma(n) = sigma(A) a1 a2 u w
   => sigma(n+h) = k sigma(n)  iff  sigma(B) b1 b2 = k sigma(A) a1 a2  <=>  sigma(B) A = k sigma(A) B  (given E1).
Admissibility (Dickson / Schinzel H for 4 linear forms): forms primitive, p=2,3 leave a free residue.
usage: tuples.py K HMAX BMAX_B  outprefix   (reads out/pairs_A2e4_B1e9.txt)
"""
import sys, math, time, json, collections
from math import gcd
from sympy import factorint, divisor_sigma

def sigma(n): return int(divisor_sigma(n))

def line_solve(beta, gamma, delta):
    """solutions of beta*u+gamma*w=delta (beta*gamma<0) as (u0,w0,m,n_) : u=u0+m s, w=w0+n_ s"""
    g = gcd(abs(beta), abs(gamma))
    if delta % g: return None
    m = abs(gamma)//g; n_ = abs(beta)//g
    if m == 1: u0 = 0
    else:
        u0 = ((delta//g) * pow((beta//g) % m, -1, m)) % m
    w0, r = divmod(delta - beta*u0, gamma)
    assert r == 0
    s0 = 0
    # shift so that u0>=1, w0>=1
    need = max(0, -(-(1-u0)//m), -(-(1-w0)//n_))
    u0 += m*need; w0 += n_*need
    return u0, w0, m, n_, g

def forms(t, u0, w0, m, n_):
    A,B,a1,a2,b1,b2 = t
    return [(a1*m, a1*u0-1), (a2*n_, a2*w0-1), (b1*m, b1*u0-1), (b2*n_, b2*w0-1)]  # P1,P2,Q1,Q2

def admissible(fs):
    for c,d in fs:
        if c <= 0 or d <= 0 or gcd(c,d) != 1: return False
    if len(set(fs)) < 4: return False
    for p in (2,3):
        ok = False
        for s in range(p):
            if all((c*s+d) % p for c,d in fs): ok = True; break
        if not ok: return False
    return True

def divisors_from_factor(f):
    ds = [1]
    for p,e in f.items():
        ds = [d*p**i for d in ds for i in range(e+1)]
    return ds

def tuples_for_pair(A, B, bmax):
    g0 = gcd(A,B); Ap = A//g0; Bp = B//g0
    out = []
    fB = factorint(B)
    for b1 in range(1, bmax+1):
        for b2 in range(b1, bmax+1):          # symmetry: b1<=b2
            N = b1*b2*Bp
            if N % Ap: continue
            M = N//Ap
            f = factorint(M)
            for a1 in divisors_from_factor(f):
                a2 = M//a1
                if b1 == b2 and a1 > a2: continue
                beta = A*a1 - B*b1; gamma = A*a2 - B*b2
                if beta == 0 or gamma == 0 or (beta > 0) == (gamma > 0): continue
                out.append((A,B,a1,a2,b1,b2))
    return out

def main():
    K = int(sys.argv[1]); HMAX = int(sys.argv[2]); bmax = int(sys.argv[3]); outp = sys.argv[4]
    maxpairs = int(sys.argv[5]) if len(sys.argv) > 5 else 3000
    tbudget = float(sys.argv[6]) if len(sys.argv) > 6 else 120
    pairs = []
    if K == 1:
        pairs += [(g,g) for g in range(1, HMAX+1)]
    src = 'out/pairs_A2e4_B1e9.txt'
    for line in open(src):
        A,B,k = map(int, line.split())
        if k == K: pairs.append((A,B))
    if K >= 5:
        import re
        txt = open('dl/oeis/A046060.txt').read() if K == 5 else open('dl/oeis/A046061.txt').read()
        vals = [int(x) for x in re.findall(r'\d{6,}', ' '.join(l for l in txt.splitlines() if l.startswith(('%S','%T','%U'))))]
        pairs += [(1,B) for B in vals]
        # also A = 5, 6-perfect B with I(A)=6/5 handled by search below for K==5
        if K == 5:
            txt6 = open('dl/oeis/A046061.txt').read()
            v6 = [int(x) for x in re.findall(r'\d{6,}', ' '.join(l for l in txt6.splitlines() if l.startswith(('%S','%T','%U'))))]
            pairs += [(5,B) for B in v6] + [(5*x,B) for B in v6 for x in (1,)]
    import os
    ex = 'out/extra_pairs_k%d.txt' % K
    onlyextra = len(sys.argv) > 7 and sys.argv[7] == 'extra'
    if onlyextra: pairs = []
    if os.path.exists(ex):
        for line in open(ex):
            a_, b_ = map(int, line.split()); pairs.append((a_, b_))
    pairs = sorted(set(pairs), key=lambda p: (max(p), p[0]*p[1]))[:maxpairs]
    cells = {h: None for h in range(1, HMAX+1)}
    best = {}
    t0 = time.time(); npairs = 0; ntup = 0
    for (A,B) in pairs:
        if all(v is not None for v in cells.values()): break
        if time.time() - t0 > tbudget: break
        # verify E-ratio exactly
        sA, sB = sigma(A), sigma(B)
        if K*sA*B != sB*A:   # sigma(B)*A = k sigma(A) B
            continue
        npairs += 1
        for t in tuples_for_pair(A,B,bmax):
            ntup += 1
            _,_,a1,a2,b1,b2 = t
            beta = A*a1 - B*b1; gamma = A*a2 - B*b2
            g = gcd(abs(beta), abs(gamma))
            h0 = (B - A) % g
            h = h0 if h0 > 0 else g
            while h <= HMAX:
                sol = line_solve(beta, gamma, h + A - B)
                if sol:
                    u0,w0,m,n_,g_ = sol
                    fs = forms(t, u0,w0,m,n_)
                    if admissible(fs):
                        size = max(c for c,d in fs)
                        if cells[h] is None or size < cells[h]['size']:
                            cells[h] = dict(h=h,k=K,A=A,B=B,a1=a1,a2=a2,b1=b1,b2=b2,beta=beta,gamma=gamma,
                                            u0=u0,w0=w0,m=m,n_=n_,forms=fs,size=size)
                h += g
    json.dump({'K':K,'HMAX':HMAX,'bmax':bmax,'pairs_used':npairs,'tuples':ntup,'cells':cells,'elapsed':time.time()-t0},
              open(outp,'w'))
    cov = [h for h,v in cells.items() if v]
    print("k=%d: pairs_used=%d tuples=%d covered %d/%d h; uncovered h: %s ; %.1fs" %
          (K,npairs,ntup,len(cov),HMAX,[h for h,v in cells.items() if not v],time.time()-t0))

if __name__ == '__main__':
    main()
