#!/usr/bin/env python3
"""Like sweep.py list mode but with capped unit orbits (memory < 1GB).  usage: sweep2.py cap m1 m2 ... """
import sys, time
import cegar, sweep
cegar.ORBIT_CAP = int(sys.argv[1])
ms = [int(a) for a in sys.argv[2:]]
files = ['sweep_all_so_far.log', 'sweep_extra.log', 'sweep_m256.log']
proven = sweep.load_proven(files) | set(range(1, 7))
print("preloaded proven:", len(proven), flush=True)
for m in ms:
    t0 = time.time()
    tag, val = sweep.decide(m, proven, tl_diag=300, tl_master=400)
    if tag in ('THM2', 'DIAG-NONE', 'CUBES-NONE'): proven.add(m)
    print(f"m={m} {tag} {val if tag!='COUNTEREXAMPLE' else ''} ({time.time()-t0:.1f}s)" + (f" B={val}" if tag=='COUNTEREXAMPLE' else ''), flush=True)
