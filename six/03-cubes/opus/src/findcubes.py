import sys, itertools
from collections import Counter
def cubes_in(A, N, d, limit=20):
    A=set(A); out=[]
    # DFS over nondecreasing multisets, maintain Q (full subset sums incl 0)
    def rec(k, start, Q, S):
        if k==d:
            out.append(tuple(S)); return len(out)>=limit
        for a in range(start, N):
            new = {(q+a)%N for q in Q}
            if all(v in A for v in new):
                if rec(k+1, a, Q|new, S+[a]): return True
        return False
    rec(0, 1, {0}, [])
    return out
N=int(sys.argv[1]); d=int(sys.argv[2]); B=set(map(int,sys.argv[3].split(',')))
A=[x for x in range(N) if x not in B]
cs=cubes_in(A,N,d,limit=100000)
print(len(cs),"cubes (multisets) in A")
# classify by number of distinct generators and residues
cnt=Counter(len(set(c)) for c in cs); print("distinct gens:",cnt)
for c in cs[:40]: print(c, sorted(set((sum(s))%N for r in range(1,d+1) for s in itertools.combinations(c,r))))
