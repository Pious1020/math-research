"""Standalone orientation witnesses for the diameter-three induction.

A part is an independent set in the *template*. Extra edges can always be
added back to the final oriented graph. No SAT library needed for checking.
"""
import json
from itertools import combinations
from pathlib import Path

def graphs():
    # Vertex 0 is the exceptional vertex. 1,2,... are the three parts in order.
    for shape in [(3,2,1),(3,2,2),(3,3,1),(3,3,2),(3,3,3)]:
        colors = [i for i,t in enumerate(shape) for _ in range(t)]
        for i in range(3):
            for j in range(i,3):
                if i==j and shape[i]<2: continue
                x = colors.index(i)
                y = colors.index(j,x+1)
                name = ''.join(map(str,shape))+'-'+str(i)+str(j)
                yield name, shape,(x+1,y+1),(),(0,)
    # One large part, then two singletons. The final ordinary vertex
    # in the large part is the vertex that may be duplicated.
    yield 'singletons',(3,1,1),(4,5),(),(0,)
    yield 'mixed-edge',(3,1,1),(1,4),((1,2),),(0,)
    yield 'same-edge',(3,1,1),(1,2),((1,2),),(0,)
    yield 'same-2path',(4,1,1),(1,3),((1,2),(2,3)),(0,)
    yield 'same-3path',(5,1,1),(1,4),((1,2),(2,3),(3,4)),(0,)
    for q in (2,6):
        yield 'star-'+str(q),(5,1,1),(1,q),tuple(combinations(range(2,6),2)),(0,1)
    yield 'marked',(5,1,1),(1,2,3,4),((1,2),),()

def edges(shape,ports,extra):
    groups=[j for j,a in enumerate(shape) for _ in range(a)]
    n=1+len(groups)
    E=[(0,j) for j in ports]+list(extra)
    E += [(i,j) for i,j in combinations(range(1,n),2) if groups[i-1]!=groups[j-1]]
    assert len(set(E))==len(E) and all(0<=i<j<n for i,j in E)
    return n,sorted(E)

def verify(name,shape,ports,extra,unmarked,s):
    n,E=edges(shape,ports,extra)
    assert int(s,16)<2**len(E)
    out=[set() for _ in range(n)]
    for k,(i,j) in enumerate(E):
        if int(s,16)>>k&1:i,j=j,i
        out[i].add(j)
    for i in range(n):
        b={z for v in out[i] for z in out[v]}
        c={z for v in b for z in out[v]}
        assert len({i}|out[i]|b|c)==n,(name,i)
        assert i in unmarked or i in c,(name,i,'triangle')
    return out

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions must be enabled')
    witnesses=json.loads(Path(__file__).with_name('templates.json').read_text())
    used=[]
    for row in graphs():
        name=row[0]
        verify(*row,witnesses[name])
        used.append(name)
    assert sorted(witnesses)==sorted(used)
    print('PASS',len(used),'templates, all distances and required triangles')
