#!/usr/bin/env python3
"""Sweep manager: decide every modulus m in [lo,hi] (exact), running CEGAR jobs in parallel.

Per m:  gcd(m,30)=1 -> THM2 ;  else diag screen (L1+L2, feasibility ILP) -> DIAG-NONE ;
        else spawn hsolve.py m (HiGHS CEGAR with exact cube oracle).
L2 cuts only use divisors already decided (in `proven`).  A job for m waits until every proper divisor of m
that is itself still pending/running has finished (so its cut is available).
usage: sweep_mgr.py lo hi workers proven_file out_log [master_tl] [skip_file]
  proven_file : initial decided set (one m per line).  out_log gets one line per decided/failed m.
"""
import sys, time, math, os, subprocess
import diag_screen
from common import K_of, divisors

def main():
    lo, hi, workers = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    pf, out = sys.argv[4], sys.argv[5]
    tl = sys.argv[6] if len(sys.argv) > 6 else '3000'
    skip = set()
    if len(sys.argv) > 7:
        skip = set(int(l.split()[0]) for l in open(sys.argv[7]) if l.strip())
    proven = set(int(l.split()[0]) for l in open(pf) if l.strip() and not l.startswith('#'))
    here = os.path.dirname(os.path.abspath(__file__))
    py = sys.executable
    os.makedirs(os.path.join(here, 'logs'), exist_ok=True)
    pending = []            # m waiting for a worker (need CEGAR)
    running = {}            # m -> (Popen, logpath)
    failed = set()
    outf = open(out, 'a')
    def emit(s):
        outf.write(s + '\n'); outf.flush(); print(s, flush=True)
    todo = [m for m in range(lo, hi + 1) if m not in proven and m not in skip]
    ti = 0
    last_status = time.time()
    while ti < len(todo) or pending or running:
        # reap finished jobs
        for m in list(running):
            p, lp = running[m]
            if p.poll() is not None:
                line = ''
                for l in open(lp):
                    if l.startswith(f'm={m} '): line = l.strip()
                if line:
                    emit(line)
                    if ' CUBES-NONE' in line or ' DIAG-NONE' in line: proven.add(m)
                    else: failed.add(m)
                else:
                    emit(f'm={m} JOB-ERROR (see {lp})'); failed.add(m)
                del running[m]
        # start pending jobs whose divisor deps are resolved
        for m in list(pending):
            if len(running) >= workers: break
            deps = [h for h in divisors(m) if 1 < h < m and (h in running or h in pending)]
            if deps: continue
            snap = os.path.join(here, 'logs', f'proven_snapshot_{m}.txt')
            with open(snap, 'w') as f: f.write('\n'.join(map(str, sorted(proven))) + '\n')
            lp = os.path.join(here, 'logs', f'm{m}.log')
            p = subprocess.Popen([py, os.path.join(here, 'hsolve.py'), str(m), snap, tl],
                                 stdout=open(lp, 'w'), stderr=subprocess.STDOUT, cwd=here)
            running[m] = (p, lp); pending.remove(m)
            emit(f'# started m={m} running={sorted(running)}')
        # classify next m (cheap screens) while there is room in the pending queue
        if ti < len(todo) and len(pending) < 2 * workers:
            m = todo[ti]; ti += 1
            if math.gcd(m, 30) == 1:
                proven.add(m); emit(f'm={m} THM2'); continue
            t0 = time.time()
            res = diag_screen.solve(m, proven, tl=120)
            if res.status == 2:
                proven.add(m); emit(f'm={m} DIAG-NONE {K_of(m)+1} ({time.time()-t0:.1f}s)')
            else:
                pending.append(m)
            continue
        time.sleep(2)
        if time.time() - last_status > 600:
            last_status = time.time()
            emit(f'# status: running={sorted(running)} pending={pending} next={todo[ti] if ti < len(todo) else None}')
    emit('# sweep finished. failed/incomplete: ' + str(sorted(failed)))

if __name__ == '__main__':
    main()
