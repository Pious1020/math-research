import sys
from collections import Counter
def dec(s):
    n=ord(s[0])-63; adj=[0]*n; k=0
    for j in range(1,n):
        for i in range(j):
            if (ord(s[1+k//6])-63)>>(5-k%6)&1: adj[i]|=1<<j; adj[j]|=1<<i
            k+=1
    return n,adj
C=Counter()
for line in sys.stdin:
    line=line.strip()
    if not line: continue
    n,adj=dec(line)
    deg=sorted(bin(a).count('1') for a in adj)
    d2=deg.count(2); d3=deg.count(3)
    C[(deg[0],d2,d3)]+=1
for k,v in sorted(C.items()): print(k,v)
