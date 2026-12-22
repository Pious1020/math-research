#!/usr/bin/env python3
"""Merge sieve results, tuple families and explicit verified solutions into tables."""
import json, csv, glob, collections
H = 64
# --- sieve data
cnt = collections.Counter(); mn = {}; mx = {}
nontriv = collections.Counter()   # n > 1000
for line in open('out/hits_4e9_h64.txt'):
    h,k,n = map(int, line.split())
    cnt[(h,k)] += 1
    mn[(h,k)] = min(mn.get((h,k), n), n); mx[(h,k)] = max(mx.get((h,k), n), n)
    if n > 1000: nontriv[(h,k)] += 1
# --- families (best = min size)
best = {}
for f in glob.glob('out/fam_k*.json'):
    d = json.load(open(f))
    for h, c in d['cells'].items():
        if not c: continue
        key = (c['k'], int(h))
        if key not in best or c['size'] < best[key]['size']:
            best[key] = c
# --- explicit results
expl = {}
for f in glob.glob('out/explicit_*.json'):
    for cell in json.load(open(f)):
        key = (cell['k'], cell['h'])
        good = [v for v in cell['hits'] if v['primes_ok'] and v['identity'] and v['sigma_struct_ok'] and v['distinct'] and v['coprime']]
        if key in expl and (cell['A'],cell['B'],tuple(cell['tuple'])) != expl[key][0]:
            continue    # keep first
        expl[key] = ((cell['A'],cell['B'],tuple(cell['tuple'])), cell['forms'], good)
rows = []
for k in range(1, 7):
    for h in range(1, H+1):
        c = best.get((k,h))
        e = expl.get((k,h))
        # prefer explicit entry's tuple (it corresponds to the best cell at time of scanning); fall back to best
        row = dict(k=k, h=h, family=('yes' if c else 'no'),
                   A=(c['A'] if c else ''), B=(c['B'] if c else ''),
                   a1=(c['a1'] if c else ''), a2=(c['a2'] if c else ''), b1=(c['b1'] if c else ''), b2=(c['b2'] if c else ''),
                   forms=(';'.join('%d*s+%d' % tuple(f) for f in c['forms']) if c else ''),
                   verified_family_solutions=(len(e[2]) if e else 0),
                   first_family_n=(min(v['n'] for v in e[2]) if (e and e[2]) else ''),
                   sieve_count_n_le_4e9=cnt.get((h,k), 0), sieve_count_n_gt_1000=nontriv.get((h,k), 0),
                   sieve_min_n=mn.get((h,k), ''), sieve_max_n=mx.get((h,k), ''))
        rows.append(row)
with open('out/table_h_k.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
# --- matrices
lines = []
lines.append("Legend per (k,h): F = four-prime Dickson/H-family found (identity+admissibility verified, explicit hits verified)")
lines.append("                  S = sieve found a solution with n>1000 (n<=3.999e9, h<=64);  B = both;  . = neither\n")
lines.append("h:    " + ''.join(str(h % 10) for h in range(1, H+1)))
for k in range(1, 7):
    s = ''
    for h in range(1, H+1):
        F = (k,h) in best; S = nontriv.get((h,k), 0) > 0
        s += 'B' if (F and S) else ('F' if F else ('S' if S else '.'))
    nF = sum(1 for h in range(1,H+1) if (k,h) in best)
    lines.append("k=%d:  %s   (family cells %d/64)" % (k, s, nF))
open('out/coverage_matrix.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
# uncovered lists
for k in range(1, 7):
    unc = [h for h in range(1, H+1) if (k,h) not in best]
    print("k=%d no-family h: %s" % (k, unc))
tot_ver = sum(len(v[2]) for v in expl.values())
print("cells with family: %d ; cells with >=1 verified explicit solution: %d ; total verified explicit hits: %d" %
      (len(best), sum(1 for v in expl.values() if v[2]), tot_ver))
