import sys, time
import cegar_old as cegar
from common import K_of
m = int(sys.argv[1]); tl = float(sys.argv[2]) if len(sys.argv) > 2 else 600
proven = set(int(l.split()[0]) for l in open('proven_all.txt') if l.strip())
t = time.time()
r = cegar.run(m, 6, None, verbose=True, proven=proven, time_limit_master=tl, feasibility=('--feas' in sys.argv))
print("RESULT m=%d" % m, r if r is None else (r[0], r[1]), round(time.time() - t, 1), flush=True)
