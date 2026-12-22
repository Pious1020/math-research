#!/usr/bin/env python3
"""Merge sweep logs -> status per modulus m.  Prints coverage and the list of m needing cube-level CEGAR."""
import re, sys, glob
status = {}
for f in ['sweep_2_128.log', 'sweep_113_320.log', 'sweep_160_230.log', 'sweep_extra.log', 'sweep_m256.log', 'sweep_extra2.log']:
    try: lines = open(f).read().splitlines()
    except FileNotFoundError: continue
    for line in lines:
        mm = re.match(r'm=(\d+) (THM2|DIAG-NONE|CUBES-NONE|INCOMPLETE|COUNTEREXAMPLE|NEEDS-CUBES)', line)
        if mm:
            m = int(mm.group(1)); s = mm.group(2)
            if m not in status or status[m] in ('INCOMPLETE',): status[m] = s
            elif s in ('THM2', 'DIAG-NONE', 'CUBES-NONE'): status[m] = s
        mm = re.match(r'm=(\d+) CEGAR-INCOMPLETE', line)
        if mm and int(mm.group(1)) not in status: status[int(mm.group(1))] = 'INCOMPLETE'
decided = sorted(m for m, s in status.items() if s in ('THM2', 'DIAG-NONE', 'CUBES-NONE'))
bad = sorted(m for m, s in status.items() if s not in ('THM2', 'DIAG-NONE', 'CUBES-NONE'))
small = set(range(1, 7))
cover = 0
while cover + 1 in small or cover + 1 in decided: cover += 1
print("all m <= %d decided 'no 6-cube-free A with |A| > 5m/6'" % cover)
print("decided beyond that:", [m for m in decided if m > cover])
print("undecided/incomplete:", bad)
cubes_needed = sorted(m for m, s in status.items() if s == 'CUBES-NONE')
print("m where diagonals alone did not suffice (cube-level CEGAR needed):", cubes_needed)
print("counts: THM2=%d DIAG-NONE=%d CUBES-NONE=%d" % tuple(sum(1 for m in status if status[m] == k) for k in ('THM2', 'DIAG-NONE', 'CUBES-NONE')))
