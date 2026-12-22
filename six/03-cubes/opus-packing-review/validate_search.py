"""Cross-check cubes.search against naive enumeration on random small sets."""
import random
from itertools import combinations_with_replacement
from cubes import search, mask
random.seed(1)
def naive(N, A, d):
    for g in combinations_with_replacement(sorted(A), d):
        sums=set()
        for x in g: sums|={(s+x)%N for s in sums}|{x}
        if sums<=A: return True
    return False
n=0
for N in range(2,15):
    for _ in range(40):
        A={x for x in range(N) if random.random()<0.8}
        for d in range(1,6):
            assert bool(search(N,mask(A),d))==naive(N,A,d),(N,A,d)
            n+=1
print('PASS search validated on',n,'random cases')
