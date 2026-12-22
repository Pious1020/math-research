"""Scan every annealing record in ../runs/*.json (read only).  For each recorded nonthreshold
strict graph ('non_threshold_strict', n = 11..16, all seeds) and for the 'strict' tier:
  (a) deficit -gap must be >= f(n-2) - 1e-9   (nothing closer than f(n-2));
  (b) every record within 1e-9 of f(n-2) must be a P4-gadget graph G(H) with H threshold and
      k = c(H)+2.
"""
import json
from collections import Counter
from pathlib import Path
from gadget import f
from classify_extremal import adjacency, decompose

runs = sorted((Path(__file__).resolve().parent.parent / 'runs').glob('*.json'))
tot = Counter()
at_f = Counter()
worst = {}
seen = {}
for p in runs:
    r = json.loads(p.read_text())
    n = r['n']
    for tier in ('non_threshold_strict', 'strict'):
        for w in r.get(tier, []):
            if w.get('threshold'):
                continue
            tot[n] += 1
            deficit = -w['gap']
            fn = f(n - 2)
            worst[n] = min(worst.get(n, 9.9), deficit - fn)
            assert deficit >= fn - 1e-9, (p.name, w)
            if abs(deficit - fn) < 1e-9:
                A = adjacency(n, int(w['graph'], 16))
                res = decompose(A)
                assert res is not None, ("not gadget", p.name, w)
                H, seq = res
                assert seq is not None and w['k'] == seq.count('J') + 2, (p.name, w, seq)
                at_f[n] += 1
                seen.setdefault(n, set()).add((seq, w['k']))
print("files scanned:", len(runs))
for n in sorted(tot):
    print(f"n={n}: nonthreshold strict records {tot[n]}; min(deficit - f(n-2)) = {worst[n]:.2e}; "
          f"records at f(n-2): {at_f[n]} (all gadget graphs G(H), H threshold, k=c+2); "
          f"distinct (H,k) classes hit {len(seen.get(n, ()))} of {2 ** (n - 5)} possible")
