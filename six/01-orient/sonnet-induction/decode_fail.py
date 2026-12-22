import sys
sys.path.insert(0,'/Users/piousvir/Documents/math/six/01-orient/agy')
from common import decode_graph6
from collections import Counter
def info(g6):
    n,edges=decode_graph6(g6)
    adj=[set() for _ in range(n)]
    for u,v in edges: adj[u].add(v); adj[v].add(u)
    deg=sorted(len(a) for a in adj)
    comp=[(u,v) for u in range(n) for v in range(u+1,n) if v not in adj[u]]
    return n,len(edges),deg,comp,adj
for fn in sys.argv[1:]:
    print('==',fn)
    for line in open(fn):
        line=line.strip()
        if not line or line[0]=='[' or line[0]=='Σ': continue
        g6=line.split()[-1]
        n,m,deg,comp,adj=info(g6)
        # describe complement: degree in complement
        cdeg=Counter()
        for u,v in comp: cdeg[u]+=1; cdeg[v]+=1
        print(g6,n,m,'deg',deg,'compl edges',comp)
