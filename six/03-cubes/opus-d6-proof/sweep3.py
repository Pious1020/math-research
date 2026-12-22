"""Classify moduli m in [lo,hi]:  THM  (30-smooth part of m is certified diag-good: Lemma 1 + lifted measure),
EXT (decided by sonnet-six exhaustive ILP: m<=176, 180, 192, 256), ORB (orbit-count ILP certificate here),
else TODO.  Subgroup rows use ceil(h/6) only for h already known (THM/EXT/ORB), else 1."""
import sys, json, glob, math, time
from orbilp import solve
def smooth_part(n):
    s = 1
    for p in (2, 3, 5):
        while n % p == 0: n //= p; s *= p
    return s
GOODP = {json.load(open(f))['P'] for f in glob.glob('certs/diag_*.json')}
EXT = set(range(1, 177)) | {180, 192, 256}
lo, hi = int(sys.argv[1]), int(sys.argv[2])
known = set(range(1, 7))
status = {}
def sub_bound(n): return -(-n // 6) if n in known else 1
for m in range(2, hi+1):
    if smooth_part(m) in GOODP: st = 'THM'
    elif m in EXT: st = 'EXT'
    else:
        t = time.time()
        val = solve(m, sub_bound=sub_bound)[0]
        st = 'ORB' if val > -(-m // 6) - 1 + 1e-6 else f'TODO(orbit-ILP {val:.0f}, need>{-(-m//6)-1})'
    if not st.startswith('TODO'): known.add(m)
    status[m] = st
    if m >= lo: print(m, st, flush=True)
json.dump({str(k): v for k, v in status.items()}, open(f'sweep3_{hi}.json', 'w'))
print('TODO:', [m for m in range(lo, hi+1) if status[m].startswith('TODO')])
