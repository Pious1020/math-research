# Independent brute-force check: is A = Z_N \ B d-cube-free?  (multisets of size d from Z_N, 0 allowed)
import sys, itertools
def has_cube(N, d, A):
    A=set(A)
    # DFS over nondecreasing multisets a_1<=...<=a_d in Z_N, keep full subset-sum set Q (incl. empty sum 0)
    def rec(k, start, Q):
        if k==d: return True
        for a in range(start, N):
            new={(q+a)%N for q in Q}
            if new <= A and rec(k+1, a, Q|new): return True
        return False
    return rec(0, 0, frozenset([0]))
def brute_check(N,d,A):
    # fully independent naive check via itertools (only for small N)
    A=set(A)
    for S in itertools.combinations_with_replacement(range(N), d):
        ok=True
        for r in range(1,d+1):
            for I in itertools.combinations(range(d), r):
                if sum(S[i] for i in I)%N not in A: ok=False; break
            if not ok: break
        if ok: return S
    return None
N=16; B16={0,4,12}; A16=[x for x in range(N) if x not in B16]
print("Z_16, A=Z_16\\{0,4,12}, |A|=",len(A16),"5-cube found (naive):",brute_check(16,5,A16))
print("Z_16 has 5-cube (dfs):",has_cube(16,5,A16))
N=80; B80=set(map(int,"0 4 12 16 20 28 32 36 44 48 52 60 64 68 76".split()))
A80=[x for x in range(N) if x not in B80]
print("Z_80: |A|=",len(A80)," 4N/5=",4*N//5," contains 5-cube:",has_cube(80,5,A80))
print("A80 == preimage of A16:", set(A80)=={x for x in range(80) if x%16 in set(A16)})
