#!/usr/bin/env python3
"""
Independent validation of the C sieve output (out/hits_4e9_h64.txt):
 V1  completeness+correctness on n<=NV: recompute sigma with a different algorithm (numpy divisor-sum sieve),
     enumerate all (h<=64,k) hits and compare as SETS with the C output restricted to n<=NV.
 V2  correctness of every reported hit with k>=4 and a random sample of others, via sympy.divisor_sigma (factorint).
 V3  family solutions (explicit_k*.json) with n<=4e9 and h<=64 must appear in the sieve output.
"""
import sys, json, random, glob
import numpy as np
from sympy import divisor_sigma

NV = 3_000_000
H = 64
hits = {}
for line in open('out/hits_4e9_h64.txt'):
    h,k,n = map(int, line.split())
    hits.setdefault((h,k), []).append(n)

# V1
sig = np.zeros(NV+H+2, dtype=np.int64)
for d in range(1, NV+H+2):
    sig[d::d] += d
mine = set()
base = sig[1:NV+1]
for h in range(1, H+1):
    other = sig[1+h:NV+1+h]
    q, r = np.divmod(other, base)
    idx = np.nonzero(r == 0)[0]
    for i in idx:
        mine.add((h, int(q[i]), int(i)+1))
theirs = set()
for (h,k), L in hits.items():
    for n in L:
        if n <= NV: theirs.add((h,k,n))
print("V1: numpy-recomputed hits n<=%d: %d ; C-sieve hits n<=%d: %d ; sets equal: %s" % (NV, len(mine), NV, len(theirs), mine == theirs))

# V2
allrows = [(h,k,n) for (h,k),L in hits.items() for n in L]
big = [r for r in allrows if r[1] >= 4]
random.seed(1)
samp = random.sample([r for r in allrows if r[1] < 4], 3000)
bad = 0
for (h,k,n) in big + samp:
    if int(divisor_sigma(n+h)) != k*int(divisor_sigma(n)): bad += 1
print("V2: sympy-checked %d hits (all k>=4: %d, random k<4: %d): failures=%d" % (len(big)+len(samp), len(big), len(samp), bad))

# V3
tot = 0; miss = 0
for f in glob.glob('out/explicit_k*.json'):
    for cell in json.load(open(f)):
        for v in cell['hits']:
            if v['n'] <= 3_999_999_000 and cell['h'] <= H:
                tot += 1
                if v['n'] not in set(hits.get((cell['h'], cell['k']), [])): miss += 1
print("V3: family solutions with n<=4e9 (h<=64): %d, missing from sieve output: %d" % (tot, miss))
