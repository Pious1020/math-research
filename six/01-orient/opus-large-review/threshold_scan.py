"""How far down does the section 3-6 argument go if the poor-pair threshold n/10 is replaced by beta*n
and the derived constants (endpoint count K, matching loss, section-4 cutoff T) are recomputed per n?
Float arithmetic; exploratory only (not a certificate)."""
import math
def ok(n, beta):
    A = (0.25 - beta) * n - 2
    if A <= 0: return False
    K = math.floor(4 * n / A)
    free = A - 2 * n / A - 2
    if free <= 0: return False
    t1 = 2 * math.log(n) + (beta * n - 2) * math.log(0.75)
    t2 = math.log(max(K * (K - 1), 1)) + free * math.log(7 / 8)
    if math.exp(t1) + math.exp(t2) >= 1: return False
    T = math.floor(2.5 * n / A)          # endpoints when one low vertex
    tmax = T + 1                          # largest t needing the 'at most one poor pair' argument
    if not ((1 - 2 * beta) * n - 4 > tmax and n / 4 - 2 * beta * n > tmax): return False
    if n * n * (5 / 6) ** (n / 4 - 3) >= 1: return False
    return True
best = None
for b1000 in range(40, 200, 2):
    beta = b1000 / 1000
    n0 = next((n for n in range(13, 3000) if all(ok(m, beta) for m in range(n, n + 400))), None)
    if n0 and (best is None or n0 < best[0]): best = (n0, beta)
    if b1000 in (60, 80, 100, 120, 140): print('beta=%.3f  argument closes from n=%s' % (beta, n0))
print('best over grid: n>=%d at beta=%.3f' % best)
