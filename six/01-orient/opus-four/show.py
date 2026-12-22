import sys
def dec(s):
    n=ord(s[0])-63; adj=[0]*n; k=0
    for j in range(1,n):
        for i in range(j):
            if (ord(s[1+k//6])-63)>>(5-k%6)&1: adj[i]|=1<<j; adj[j]|=1<<i
            k+=1
    return n,adj
for line in sys.stdin:
    line=line.strip()
    if not line: continue
    n,adj=dec(line)
    full=(1<<n)-1
    deg=[bin(a).count('1') for a in adj]
    F=[(full&~adj[v]&~(1<<v)) for v in range(n)]
    Fe=[(i,j) for i in range(n) for j in range(i+1,n) if F[i]>>j&1]
    print(line,'deg',deg)
    print('   F-edges:',' '.join(f'{i}{j}' if n<=10 else f'{i}-{j}' for i,j in Fe))
    low=[v for v in range(n) if deg[v]<=3]
    for v in low:
        print('   low',v,'deg',deg[v],'N=',[u for u in range(n) if adj[v]>>u&1])
