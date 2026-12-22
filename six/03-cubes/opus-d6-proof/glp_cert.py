"""Run graded LP for 30-smooth P <= hi, extract an exact rational dual certificate for every GOOD P,
write certs/glp_P.json.  The certificate is checked by verify_glp.py (independent code)."""
import sys, json, os, math, time
from fractions import Fraction
import numpy as np
from glp import solve, smooth, divisors, phi
os.makedirs('certs', exist_ok=True)
def rationalize(P, G, rows, rhs, tags, y):
    cost = [phi(P // g) for g in G]
    best = None
    for den in (12, 60, 360, 2520, 27720, 720720, 10**8):
        Y = [Fraction(float(v)).limit_denominator(den) if v > 1e-12 else Fraction(0) for v in y]
        # exact column check, rescale to feasibility
        A = [[Fraction(int(round(a))) for a in r] for r in rows]
        lhs = [sum(Y[k] * A[k][j] for k in range(len(rows))) for j in range(len(G))]
        s = max([lhs[j] / cost[j] for j in range(len(G))] + [Fraction(1)])
        Y = [v / s for v in Y]
        R = [Fraction(r).limit_denominator(10**6) for r in rhs]
        bound = sum(Y[k] * R[k] for k in range(len(rows)))
        if bound >= Fraction(P, 6): return Y, bound
        best = (Y, bound)
    return None, best[1]
if __name__ == '__main__':
    lo, hi = int(sys.argv[1]), int(sys.argv[2]); maxnodes = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    good = set(json.load(open('good.json'))) if os.path.exists('good.json') and lo > 1 else set()
    for P in range(1, hi+1):
        if not smooth(P): continue
        if P < lo:
            continue
        t = time.time()
        val, beta, G, rows, rhs, tags, res, comp = solve(P, good=good, maxnodes=maxnodes)
        ok = val >= P/6 - 1e-9
        msg = ''
        if ok:
            y = -np.array(res.ineqlin.marginals)
            Y, bound = rationalize(P, G, rows, rhs, tags, y)
            if Y is None:
                ok = False; msg = f'rational cert failed bound={float(bound):.6f}'
            else:
                cert = {'P': P, 'classes': G, 'rows': [], 'bound': str(bound)}
                for k, (tag, r) in enumerate(zip(tags, rhs)):
                    if Y[k] == 0: continue
                    cert['rows'].append({'type': tag[0], 'data': list(tag[1]) if tag[0] == 'cube' else tag[1],
                                         'rhs': str(Fraction(r).limit_denominator(10**6)), 'y': str(Y[k])})
                json.dump(cert, open(f'certs/glp_{P}.json', 'w'))
                msg = f'cert rows={len(cert["rows"])} bound={bound}'
        if ok: good.add(P)
        json.dump(sorted(good), open('good.json', 'w'))
        bstr = ' '.join(f'{g}:{b:.4g}' for g, b in zip(G, beta) if b > 1e-9)
        print(f'P={P} GLP={val:.6f} P/6={P/6:.6f} ratio={val/(P/6):.4f} {"GOOD" if ok else "bad"} complete={comp} rows={len(rows)} t={time.time()-t:.1f}s {msg} | beta {bstr}', flush=True)
