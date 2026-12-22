from itertools import permutations,combinations,product
from collections import Counter
from functools import cache
def parity(t):
    return sum(x>y for i,x in enumerate(t) for y in t[i+1:])%2
C4=tuple(combinations(range(6),4))
@cache
def sign(t,code=326):return ((code>>C4.index(tuple(sorted(t))))&1)^parity(t)
def templates(code=326):
    for a,b,*u in permutations(range(6)):
        c={sign((a,b,i,j),code) for i,j in combinations(u,2)}
        if len(c)==1:
            yield tuple(u),a,b,c.pop(),sign(tuple(u),code),tuple(sign((a,)+t,code) for t in combinations(u,3)),tuple(sign((b,)+t,code) for t in combinations(u,3))
def sides(code=326):
    for a,*u in permutations(range(6)):
        yield tuple(sign(t,code) for t in combinations(u,4)),tuple(sign((a,)+t,code) for t in combinations(u,3)),(a,)+tuple(u)
if __name__=='__main__':
    print(*templates(),sep='\n')
    print('base6 counts on total sign',Counter(sum(sign(t) for t in combinations(p,4)) for p in permutations(range(6))))
    for x in (0,1):
        for z in (0,1):
            stats=Counter((a.count(1-x),b.count(1-z)) for a,b,_ in sides())
            print('base',x,'side',z,[(s,i) for s,i in sorted(stats.items()) if 2*s[0]+s[1]<=6])
