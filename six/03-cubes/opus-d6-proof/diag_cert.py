"""For every 30-smooth P <= hi that is diag-good, extract a measure mu on Z_P (unit-invariant, from the LP dual),
round to exact rationals, and verify by brute force:  nu(y) = sum_{j=1..5} mu({x: jx=y}) <= (6/P) * mass(mu).
Writes certs/diag_P.json (mu per gcd class) and prints one line per P."""
import sys, json, math, os
from fractions import Fraction as F
from diaglift import solve, smooth, phi, divisors
os.makedirs('certs', exist_ok=True)
def brute(P, mu_cls):
    mu = [mu_cls.get(math.gcd(x, P), F(0)) for x in range(P)]
    nu = [F(0)] * P
    for x in range(P):
        if mu[x]:
            for j in range(1, 6): nu[(j*x) % P] += mu[x]
    return sum(mu), max(nu)
hi = int(sys.argv[1]); good = []
for P in range(1, hi+1):
    if not smooth(P): continue
    val, res, G, A, b, tags = solve(P)
    if val < P/6 - 1e-9: continue
    y = -res.ineqlin.marginals
    ok = False
    for den in (60, 2520, 720720, 10**9):
        mu_cls = {g: F(float(yy) / phi(P // g)).limit_denominator(den) for g, yy in zip(G, y) if yy > 1e-13}
        mass, mx = brute(P, mu_cls)
        if mass > 0 and mx * P <= 6 * mass: ok = True; break
    print(f'P={P} {"CERT OK" if ok else "CERT FAIL"} mass={mass} max_nu*P/(6*mass)={mx*P/(6*mass) if mass else None}', flush=True)
    if ok:
        good.append(P)
        json.dump({'P': P, 'mu_by_gcd': {str(g): str(v) for g, v in mu_cls.items()}}, open(f'certs/diag_{P}.json', 'w'))
print('certified diag-good P:', good)
