"""CEGAR search: unbounded 6-constrained classes of 4-hypertournaments passing
exact one-point amalgamation over bases of size <=5 and the 7-vertex extension test.
Mode 'nonpred': additionally require that the class is NOT Forb(F) with F pair-cancelling.
Mode 'all': enumerate every surviving class (with blocking clauses)."""
import subprocess, sys, time
from pysat.solvers import Cadical153
mode = sys.argv[1] if len(sys.argv) > 1 else 'nonpred'
T = []
for line in open('types6.txt'):
    p = line.split()
    if p[0] == 'LIN': LIN = (int(p[1]), int(p[2])); continue
    T.append(dict(id=int(p[0]), code=int(p[1]), orb=int(p[2]), pc=int(p[3]), sub=[int(ch) for ch in p[4]]))
NT = len(T)
X = lambda t: t + 1
Y = lambda d: NT + 1 + d
nonpc = [t['id'] for t in T if not t['pc']]
Z = {t: NT + 4 + i for i, t in enumerate(nonpc)}
S = Cadical153()
for d in range(3):
    S.add_clause([-Y(d)] + [X(t['id']) for t in T if d in t['sub']])
    for t in T:
        if d in t['sub']: S.add_clause([-X(t['id']), Y(d)])
S.add_clause([X(LIN[0]), X(LIN[1])])
for line in open('cons4.txt'):
    a, b = line.split('|'); u1, u2 = map(int, a.split())
    S.add_clause([-Y(u1), -Y(u2)] + [X(int(v)) for v in b.split()])
for line in open('cons3.txt'):
    a, b = line.split('|'); S.add_clause([Y(int(v)) for v in b.split()])
if mode == 'nonpred':
    S.add_clause([-Y(1)] + [Z[t] for t in nonpc])
    for t in nonpc:
        S.add_clause([-Z[t], -X(t)])
        for d in set(T[t]['sub']): S.add_clause([-Z[t], Y(d)])
LOG = open('learned_%s.txt' % mode, 'a')
import os
if os.path.exists('learned_all.txt') or os.path.exists('learned_nonpred.txt'):
    for fn in ('learned_all.txt','learned_nonpred.txt'):
        if not os.path.exists(fn): continue
        for l in open(fn):
            if l.startswith('F8'):
                _, Sp, Rp = l.split('|'); S.add_clause([-X(int(v)) for v in Sp.split()] + [X(int(v)) for v in Rp.split()]); continue
            a, b = l.split('|'); p = a.split(); R = [X(int(v)) for v in b.split()]
            if p[0] == 'F5': S.add_clause([-X(int(p[4])), -X(int(p[5]))] + R)
            elif p[0] == 'FE': S.add_clause([-X(int(p[1]))] + R)
P = subprocess.Popen(['./check6'], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
assert P.stdout.readline().startswith('READY')
P8 = subprocess.Popen(['./check8'], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
assert P8.stdout.readline().startswith('READY')
TLIM = float(sys.argv[2]) if len(sys.argv) > 2 else 420
n8 = 0
it = 0; nclauses = 0; survivors = []; t0 = time.time()
while S.solve():
    m = S.get_model(); A = [t for t in range(NT) if m[X(t) - 1] > 0]
    mask = sum(1 << t for t in A)
    P.stdin.write('%x %x\n' % (mask & ((1 << 64) - 1), mask >> 64)); P.stdin.flush()
    fails = []
    while True:
        l = P.stdout.readline().strip()
        if l.startswith('END'): break
        fails.append(l)
    it += 1
    if fails:
        for l in fails:
            a, b = l.split('|'); p = a.split(); R = [X(int(v)) for v in b.split()]
            if p[0] == 'F5': S.add_clause([-X(int(p[4])), -X(int(p[5]))] + R)
            else: S.add_clause([-X(int(p[1]))] + R)
            nclauses += 1
            LOG.write(l + '\n')
        LOG.flush()
    else:
        P8.stdin.write('%x %x %d\n' % (mask & ((1 << 64) - 1), mask >> 64, it)); P8.stdin.flush()
        f8 = []
        while True:
            l = P8.stdout.readline().strip()
            if l.startswith('END'): break
            f8.append(l)
        if f8:
            for l in f8:
                _, Sp, Rp = l.split('|')
                S.add_clause([-X(int(v)) for v in Sp.split()] + [X(int(v)) for v in Rp.split()])
                LOG.write(l + '\n'); n8 += 1
            LOG.flush()
            if time.time() - t0 > TLIM: print('TIMEOUT'); break
            continue
        forb = sorted(set(range(NT)) - set(A)); survivors.append(forb)
        print('SURVIVOR forbidden-6-types=', forb, flush=True)
        S.add_clause([-X(t) for t in A] + [X(t) for t in forb])
    if time.time() - t0 > TLIM: print('TIMEOUT'); break
    if it % 20 == 0: print('iter', it, 'A6size', len(A), 'F8', n8, 'learned', nclauses, 'survivors', len(survivors), '%.0fs' % (time.time() - t0), flush=True)
print('DONE mode=%s iterations=%d learned=%d survivors=%d time=%.0fs' % (mode, it, nclauses, len(survivors), time.time() - t0))
import json; json.dump(survivors, open('survivors_%s.json' % mode, 'w'))
