"""Independent verification of the finite part of the 4-ary Ramsey obstruction.
Standard library only. Does not consume any table from an agent or solver.
"""
from itertools import permutations, combinations, product
from collections import Counter
from pathlib import Path
import json

quads=tuple(combinations(range(6),4))
qidx={t:i for i,t in enumerate(quads)}
sides=tuple(combinations(range(1,6),3))
base=tuple(combinations(range(1,6),4))

def value(c, t):
    parity=sum(int(x>y) for x,y in combinations(t,2))%2
    return (c>>qidx[tuple(sorted(t))]&1)^parity

def permute(c,p):
    return sum(value(c,tuple(p[i] for i in q)) << j for j,q in enumerate(quads))

def all_types():
    universe={}
    reps=[]
    for i in range(32768):
        if i in universe:
            continue
        orbit={permute(i,p) for p in permutations(range(6))}
        assert i==min(orbit) and orbit.isdisjoint(universe)
        universe.update(dict.fromkeys(orbit,len(reps)))
        reps.append(i)
    assert len(universe)==32768 and len(reps)==68
    return universe,reps

def code(q):
    return sum(q[E] << j for j,E in enumerate(quads))

def force(t,styles):
    """The resulting six-type when the link of the two new vertices is constant t."""
    x,u,v=styles
    M={(2,3,4,5):x}
    for i in (0,1):
        for J,bit in zip(combinations(range(2,6),3), (u,v)[i]):
            M[(i,)+J]=bit
    for J in combinations(range(2,6),2):
        M[(0,1)+J]=t
    return code(M)

def all_sides(g,a,b,u,v):
    """Overestimate all possible induced six-point sides after deletion."""
    # 6 base vertices. At most two blocks, intersecting in at most two.
    background=dict.fromkeys(quads,g)
    yield code(background)
    for q in quads:
        for f in (u,v):
            one=background|{q:f[0]}
            yield code(one)
            for p in quads:
                if len(set(q)&set(p))==2:
                    for h in (u,v):
                        yield code(one|{p:h[0]})
    # 5 base vertices and one of the two new ones, ordered first.
    for i,default in ((1,a),(2,b)):
        H=dict.fromkeys(base,g)|{(0,)+J:default for J in sides}
        E=[(0,)+J for J in sides]
        changed=any(1-default in t[i] for t in (u,v))
        # No full block. Each nondefault triple costs at least one.
        for k in range(4 if changed else 1):
            for tiles in combinations(E,k):
                if k==3 and len(set().union(*tiles))<6:
                    continue
                yield code(H|dict.fromkeys(tiles,1-default))
        # A full block. All remaining blocks cost at most one in total.
        for q in base:
            for t in (u,v):
                W=H|{q:t[0]}
                for J,z in zip(combinations(q,3),t[i]):
                    W[(0,)+J]=z
                yield code(W)
                if changed:
                    for e in E:
                        if set(e[1:])-set(q):
                            yield code(W|{e:1-default})

def main():
    num,reps=all_types()
    c=326
    memberships=[J for j,J in enumerate(quads) if (c>>j)&1]
    assert num[c]==59 and memberships==[(0,1,2,4),(0,1,2,5),(0,2,3,4),(0,2,4,5)]
    assert all((value(c,(3,5)+t)==0) for t in combinations((4,0,1,2),2))
    permuted={permute(c,p) for p in permutations(range(6))}
    linkweights=Counter()
    for z in permuted:
        if all(z>>qidx[t]&1==0 for t in base):
            linkweights[sum(z>>qidx[(0,)+t]&1 for t in sides)] += 1
    assert min(linkweights)==4
    print('X59. Orbit size',len(permuted),'min total ones',min(z.bit_count() for z in permuted),
          'weight histogram with constant-0 base',dict(linkweights))
    log=json.loads((Path(__file__).parent/'templates.json').read_text())
    for row in log:
        t,g,a,b,u,v=row
        assert a!=b or any(z[1]!=z[2] for z in (u,v))
        assert num[force(0,u)]==num[force(1,v)]==t
        present={num[c] for c in all_sides(g,a,b,u,v)}
        assert t not in present
        print('class',t,'code',reps[t], 'possible six-types',len(present),'other allowed prohibitions',sorted(set(range(68))-present-{t}))
    assert len(set(row[0] for row in log))==12
    print('PASS')
if __name__=='__main__':
    if not __debug__:raise ValueError("Do not disable assertions")
    main()
