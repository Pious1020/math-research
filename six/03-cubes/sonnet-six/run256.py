import cegar, time, sys
from sweep import load_proven
cegar.ORBIT_CAP = int(sys.argv[2])
m = int(sys.argv[1])
proven = load_proven(['sweep_all_so_far.log']) | set(range(1, 7))
t = time.time()
r = cegar.run(m, 6, None, verbose=True, proven=proven, time_limit_master=400)
print("RESULT m=%d" % m, r if r is None else (r[0], r[1]), round(time.time() - t, 1), flush=True)
