#!/usr/bin/env python3
"""Decide one modulus m (exact, rigorous): diag screen (L1+L2) then HiGHS CEGAR with exact C cube oracle.
usage: hsolve.py m proven_file [master_time_limit_s] [orbit_cap]
Prints a final line  'm=<m> <TAG> ...'   TAG in THM2 DIAG-NONE CUBES-NONE COUNTEREXAMPLE INCOMPLETE
"""
import sys, time, math
import cegar_old as cegar
import diag_screen
from common import K_of

def decide(m, proven, tl_master=3000, orbit_cap=None, verbose=True):
    t0 = time.time()
    if math.gcd(m, 30) == 1:
        return 'THM2', None, 0.0
    res = diag_screen.solve(m, proven, tl=600)
    if res.status == 2:
        return 'DIAG-NONE', K_of(m) + 1, time.time() - t0
    if res.status != 0:
        pass  # fall through to cegar
    if orbit_cap: cegar.ORBIT_CAP = orbit_cap
    r = cegar.run(m, 6, None, verbose=verbose, proven=proven, time_limit_master=tl_master, feasibility=True)
    if r is None: return 'INCOMPLETE', None, time.time() - t0
    if r[1] is None: return 'CUBES-NONE', r[0], time.time() - t0
    return 'COUNTEREXAMPLE', r[1], time.time() - t0

if __name__ == '__main__':
    m = int(sys.argv[1]); pf = sys.argv[2]
    tl = float(sys.argv[3]) if len(sys.argv) > 3 else 3000
    cap = int(sys.argv[4]) if len(sys.argv) > 4 else None
    proven = set(int(l.split()[0]) for l in open(pf) if l.strip() and not l.startswith('#'))
    tag, val, dt = decide(m, proven, tl, cap)
    print(f"m={m} {tag} {val if tag != 'COUNTEREXAMPLE' else ''} ({dt:.1f}s)" + (f" B={val}" if tag == 'COUNTEREXAMPLE' else ''), flush=True)
