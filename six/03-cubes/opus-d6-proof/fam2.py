import sys, time
from symlp import solve as lpsolve
P = int(sys.argv[1]); primes = [int(a) for a in sys.argv[2:]]
for p in primes:
    m = P * p; t = time.time()
    v1 = lpsolve(m)[0]
    print(f'P={P} p={p} m={m} LP={v1:.4f} m/6={m/6:.4f} (LP-1)/p={(v1-1)/p:.4f} P/6={P/6:.4f} t={time.time()-t:.1f}', flush=True)
