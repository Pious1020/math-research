"""Coverage of the one-vertex reduction (Lemma X) at the exact threshold e=M(n).
For each bridgeless G (n vertices, e=M(n)=C(n-2,2)+4) test whether some v has G-v bridgeless and
2-orientable (diam<=2).  Then every orientation of v with >=1 in and >=1 out arc gives diam<=3 (Lemma X).
Black-box: ../agy/orient_solver.c compiled to bin/orient (parent's solver, used only on G-v graphs).
Usage: python3 lemmaX_coverage.py n
"""
import sys, subprocess
from collections import Counter, defaultdict
sys.path.insert(0,'/Users/piousvir/Documents/math/six/01-orient/agy')
from common import decode_graph6
GENG='/tmp/five-deps-20261219/nauty2_9_3/geng'
def enc_g6(n, adj):
    bits=[]
    for j in range(1,n):
        for i in range(j):
            bits.append(1 if j in adj[i] else 0)
    while len(bits)%6: bits.append(0)
    s=chr(n+63)
    for k in range(0,len(bits),6):
        v=0
        for b in bits[k:k+6]: v=v*2+b
        s+=chr(v+63)
    return s
def main(n):
    M=(n-2)*(n-3)//2+4
    out=subprocess.run([GENG,'-cq','-d2',str(n),f'{M}:{M}'],capture_output=True,text=True).stdout.split()
    graphs=[]
    sub=set()
    for g6 in out:
        nn,edges=decode_graph6(g6)
        adj=[set() for _ in range(n)]
        for u,v in edges: adj[u].add(v); adj[v].add(u)
        subs=[]
        for v in range(n):
            keep=[x for x in range(n) if x!=v]
            idx={x:i for i,x in enumerate(keep)}
            a2=[set(idx[y] for y in adj[x] if y!=v) for x in keep]
            s=enc_g6(n-1,a2)
            subs.append(s); sub.add(s)
        graphs.append((g6,adj,subs))
    inp='\n'.join(sorted(sub))+'\n'
    r=subprocess.run(['./bin/orient','--target','2'],input=inp,capture_output=True,text=True)
    status={}
    for line in r.stdout.splitlines():
        p=line.split()
        status[p[-1]]=(p[0]=='1')
    # status missing => not bridgeless
    tab=Counter(); bad=[]
    for g6,adj,subs in graphs:
        deg=sorted(len(a) for a in adj)
        L=sum(1 for d in deg if d<=3)
        okv=[v for v in range(n) if status.get(subs[v],False)]
        tab[(L,deg[0],bool(okv))]+=1
        if not okv: bad.append((g6,deg))
    print('n',n,'M',M,'graphs',len(graphs),'distinct G-v',len(sub),'stderr',r.stderr.strip())
    for k in sorted(tab): print('  |L|=%d mindeg=%d LemmaX_applies=%s : %d'%(k[0],k[1],k[2],tab[k]))
    return bad
if __name__=='__main__':
    bad=main(int(sys.argv[1]))
