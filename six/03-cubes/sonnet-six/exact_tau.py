#!/usr/bin/env python3
"""Exact minimum size tau(m) of a hitting set B (0 in B) for all 6-cubes of Z_m  (no diagonal rows, no cuts).
usage: exact_tau.py m1 m2 ...   (m <= 512).  Prints tau(m), 6*tau/m and a witness B."""
import sys, time, cegar
for m in map(int, sys.argv[1:]):
    t0 = time.time()
    r = cegar.run(m, 6, None, verbose=False, target=m, use_diag=False, use_cuts=False)
    if r is None: print(f"m={m}: incomplete"); continue
    tau, B = r
    print(f"m={m}: tau={tau}  m/6={m/6:.3f}  6*tau/m={6*tau/m:.4f}  B={B}  ({time.time()-t0:.1f}s)", flush=True)
