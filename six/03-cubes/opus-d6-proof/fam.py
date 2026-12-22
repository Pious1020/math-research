import sys, time
from symlp import solve as lpsolve
from orbilp import solve as ilpsolve
P = int(sys.argv[1]); primes = [int(a) for a in sys.argv[2:]]
for p in primes:
    m = P * p; t = time.time()
    v1 = lpsolve(m)[0]
    v2 = ilpsolve(m)[0]
    print(f'm={m}={P}*{p} LP={v1:.4f} orbitILP={v2:.4f} m/6={m/6:.4f} LP/(m/6)={v1/(m/6):.4f} t={time.time()-t:.1f}', flush=True)
