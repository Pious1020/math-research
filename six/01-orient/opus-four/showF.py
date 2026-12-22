import sys
from collections import Counter
def dec(s):
    n=ord(s[0])-63; adj=[0]*n; k=0
    for j in range(1,n):
        for i in range(j):
            if (ord(s[1+k//6])-63)>>(5-k%6)&1: adj[i]|=1<<j; adj[j]|=1<<i
            k+=1
    return n,adj
isG = len(sys.argv)>1 and sys.argv[1]=='--g'
C=Counter()
for line in sys.stdin:
    line=line.strip()
    if not line: continue
    n,A=dec(line)
    full=(1<<n)-1
    if isG: adj=A
    else: adj=[full&~A[v]&~(1<<v) for v in range(n)]
    deg=[bin(a).count('1') for a in adj]
    F=[(full&~adj[v]&~(1<<v)) for v in range(n)]
    nF=sum(bin(x).count('1') for x in F)//2
    cdeg=sorted(n-1-d for d in deg)
    low=[(v,deg[v],[u for u in range(n) if adj[v]>>u&1]) for v in range(n) if deg[v]<=3]
    print(line,'|E(F)|=',nF,'cdeg',cdeg,'low',low)
