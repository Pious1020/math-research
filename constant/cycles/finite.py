"""Exact finite counting and independent direct enumeration for cycle survival.

p[n] is evaluated as numerator n!*p[n] using the exponential formula on
the odd part of each possible cycle length. No limiting formulas appear.
"""
import argparse
from collections import Counter
from itertools import permutations
from math import comb, factorial
from fractions import Fraction
from pathlib import Path


def counts(N):
    weights = [0]*(N+1)
    weights[0] = 1
    for odd in range(1,N+1,2):
        new = weights.copy()
        length = odd
        while length <= N:
            for total in range(length, N+1, length):
                # Labeled sets of total/length cycles of this common length.
                block = factorial(total)//(length**(total//length)*factorial(total//length))
                for n in range(total,N+1):
                    new[n] += weights[n-total]*comb(n,total)*block
            length *= 2
        weights = new
    return weights


def cycle_diversity(p):
    remaining = set(range(len(p)))
    seen = set()
    while remaining:
        x = remaining.pop()
        y = p[x]
        length = 1
        while y != x:
            remaining.remove(y)
            y = p[y]
            length += 1
        seen.add(length)
    return len(seen)


def direct(n):
    dist = Counter()
    for p in permutations(range(n)):
        start = cycle_diversity(p)
        q = p
        for _ in range(n.bit_length()):
            q = tuple(q[x] for x in q)
        dist[start-cycle_diversity(q)] += 1
    return dist


def main(N, bruteforce):
    counts_by_size = counts(N)
    for n in range(bruteforce+1):
        dist = direct(n)
        assert counts_by_size[n] == dist[0]
        assert sum(dist.values()) == factorial(n)
    print("Checked every permutation at n = 0 to",bruteforce)
    print("Surviving permutations, starting at n = 0")
    print(",".join(str(x) for x in counts_by_size[:21]))
    a = [Fraction(x,factorial(n)) for n,x in enumerate(counts_by_size)]
    print("n, probability, n*(p[n]-p[n-1])")
    for n in range(3,min(25,N)+1):
        print(n,str(a[n]),str(n*(a[n]-a[n-1])))
    print("power, scaled jump after 2^k + 1, scaled jump after 2^k + 3")
    for k in range(2,N.bit_length()):
        m = 2**k
        if m+3<=N:
            print(k,*(float(n*(a[n]-a[n-1])) for n in (m+1,m+3)))


if __name__=="__main__":
    args=argparse.ArgumentParser()
    args.add_argument("--N",type=int,default=265)
    args.add_argument("--brute",type=int,default=8)
    opt=args.parse_args()
    main(opt.N,opt.brute)
