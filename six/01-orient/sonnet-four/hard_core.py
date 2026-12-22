import sys
sys.path.insert(0, '/Users/piousvir/Documents/math/six/01-orient/agy')
from common import decode_graph6
from collections import Counter
n = int(sys.argv[1])
res = set(l.strip() for l in open(f'residual_n{n}.g6'))
irr = [l.strip() for l in open(f'Eirr_n{n}.g6')]
hard = [g for g in irr if g in res]
print(f"n={n}: E-irreducible={len(irr)}  of which S-residual (neither reduction applies)={len(hard)}")
pat = Counter()
for g in hard:
    nn, edges = decode_graph6(g)
    deg = [0]*nn
    for u, v in edges: deg[u] += 1; deg[v] += 1
    adj = [set() for _ in range(nn)]
    for u, v in edges: adj[u].add(v); adj[v].add(u)
    low = sorted(d for d in deg if d <= (nn-1)//2 - 1)
    pat[tuple(sorted(deg))] += 1
for k, c in sorted(pat.items()): print(c, k)
open(f'hard_n{n}.g6', 'w').write("\n".join(hard) + "\n")
