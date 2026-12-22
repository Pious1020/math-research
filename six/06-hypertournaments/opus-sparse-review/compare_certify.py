#!/usr/bin/env python3
"""Load obstruction/certify.py read-only (no bytecode) and compare its side
overestimate with indep.py's exact (2)-constrained enumeration, row by row."""
import sys, json, importlib.util
sys.dont_write_bytecode = True
from pathlib import Path
from indep import Space, all_sides
OB = Path(__file__).resolve().parent.parent / 'obstruction'
spec = importlib.util.spec_from_file_location('cert', OB / 'certify.py')
cert = importlib.util.module_from_spec(spec); spec.loader.exec_module(cert)
num, reps = cert.all_types()
sp = Space(4, 6).build()
assert reps == sp.reps, 'numberings differ'
for t, g, a, b, u, v in json.loads((OB / 'templates.json').read_text()):
    theirs = {num[c] for c in cert.all_sides(g, a, b, u, v)}
    P = [((w[0],), tuple(w[1]), tuple(w[2])) for w in (u, v)]
    mine = all_sides(sp, g, a, b, *P)
    print(t, 'theirs', len(theirs), 'mine', len(mine), 'equal' if mine == theirs else ('mine<=theirs' if mine <= theirs else 'MINE NOT SUBSET: %s' % sorted(mine - theirs)))
