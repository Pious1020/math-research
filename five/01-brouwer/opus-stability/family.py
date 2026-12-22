"""Extremal family K_N + two pendants at distinct core vertices, k=N-1.
Compare Delta with closed form, with the projector SOS bound sum c_ij^2, and print the local c's."""
import numpy as np
from common import *

print("N n  Delta(k=N-1)      formula          2/N^3            sumc2           sumc2/Delta  min_k Delta  argmin")
for N in [3, 4, 5, 6, 8, 10, 14, 20, 30, 50]:
    A = extremal(N)
    n = N + 2
    D = deficits(A)
    k = N - 1
    P, gap = projector(A, k)
    s = sumc2(A, P)
    print(N, n, f"{D[k-1]:.12e} {delta_formula(N):.12e} {2/N**3:.12e} {s:.12e} {s/D[k-1]:.6f} {D[:-1].min():.3e} {1+int(np.argmin(D[:-1]))}  gap={gap:.3f}")
    if N in (6, 20):
        C = cmatrix(A, P)
        p, q, a, b, r = N, N + 1, 0, 1, 2
        print("   diag P: p,q,a,b,r =", np.round([P[p,p], P[q,q], P[a,a], P[b,b], P[r,r]], 6))
        lab = dict(p=p, q=q, a=a, b=b, r=r)
        for x, y in combinations("pqabr", 2):
            i, j = lab[x], lab[y]
            print(f"   c[{x}{y}]={C[i,j]: .3e}  edge={A[i,j]}  P={P[i,j]: .5f}")
        # contribution split
        rr = list(range(2, N))
        print("   sum c^2 over pairs touching {p,q}:", sum(C[i, j]**2 for i in range(n) for j in range(i+1, n) if i in (p, q) or j in (p, q)))
