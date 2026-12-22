# Run sonnet-six's CEGAR (exact) for one modulus, with subgroup cuts ceil(h/6) for proper divisors
# (valid: all h <= 176 are decided by sonnet-six, the others are proved in this directory's sweeps).
import sys, time, os
_d = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(_d, 'sonnet-six') if os.path.isdir(os.path.join(_d, 'sonnet-six')) else os.path.join(_d, '..', 'sonnet-six'))
import cegar
m = int(sys.argv[1]); cap = int(sys.argv[2]) if len(sys.argv) > 2 else 0
if cap: cegar.ORBIT_CAP = cap
t = time.time()
r = cegar.run(m, 6, None, verbose=True, proven=None, time_limit_master=1500)
print("RESULT m=%d" % m, r, round(time.time() - t, 1), flush=True)
