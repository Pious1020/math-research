"""Zero-free sequences of length exactly (k-1)m with no k disjoint zero-sums
that are NOT of form (1): counts beyond thm1_check.py's range."""
from itertools import combinations_with_replacement
from thm1_check import make_pack, normal_units
import sys
for k, m in [(2,9),(2,10),(3,7),(3,8),(4,6)]:
    P = make_pack(m); h=(k-1)*m; bad=0; ex=None
    for ms in combinations_with_replacement(range(1,m),h):
        c=tuple(ms.count(i) for i in range(m))
        if P(c)<k and not normal_units(m,c,k):
            bad+=1; ex=ex or ms
    print(f'k={k} m={m} h={h}: zero-free non-normal {bad}', ex or '', flush=True)
