"""Mod 11 initial types for P with zero a multiple root and centroid 1."""
from itertools import combinations
from math import comb
import collections
from pathlib import Path
import json
def coefficients(S):
    a=[1,-1]
    for i in range(2,11):
        a.append(-sum(comb(i,j)*v for j,v in enumerate(a)) if i in S else 0)
    return a
def conditions(S):
    a=coefficients(S)
    return sum(comb(12,i)*v for i,v in enumerate(a))
def profiles():
    for m in range(10):
        for S in combinations(range(2,11),m):
            if conditions(S)%121==0:yield S
if __name__=='__main__':
    S=list(profiles()); print(len(S));print(collections.Counter(map(len,S))); print(collections.Counter(max(s) for s in S))
    for s in S:
        a=coefficients(s)
        print(''.join('AB'[i in s] for i in range(2,11)),s,conditions(s)//121,[a[i]%11 for i in s])
