"""Optional regeneration with python-sat. The independent checker is templates.py."""
from functools import cache
from itertools import count, pairwise
from pysat.solvers import Solver
import json
from templates import graphs,edges,verify

def solve(n,E,skip):
    V=range(n)
    with Solver(name='g4') as solver:
        ids=count(1)
        @cache
        def var(i,j):
            return next(ids) if i<j else -var(j,i)
        adj=[set() for _ in V]
        for i,j in E:
            adj[i].add(j)
            adj[j].add(i)
        @cache
        def route(path):
            y=next(ids)
            for i,j in pairwise(path):
                solver.add_clause([-y,var(i,j)])
            return y
        for i in V:
            for j in V:
                if i==j and i in skip: continue
                ways=[var(i,j)] if j in adj[i] else []
                for k in sorted(adj[i]):
                    if i!=j and j in adj[k]:
                        ways.append(route((i,k,j)))
                    for l in sorted(adj[j]):
                        if k!=j and l!=i and l in adj[k]:
                            ways.append(route((i,k,l,j)))
                solver.add_clause(ways)
        if not solver.solve(): raise ValueError('No witness')
        model=set(solver.get_model())
        return format(sum(1<<k for k,p in enumerate(E) if var(*p) not in model),'x')

out={}
for row in graphs():
    name,shape,ports,extra,skip=row
    s=solve(*edges(shape,ports,extra),skip)
    verify(*row,s)
    out[name]=s
print(json.dumps(out,indent=2))
