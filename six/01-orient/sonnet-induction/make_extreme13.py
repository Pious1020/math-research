"""Unique 'all-distinct' |L|=2 graph at n=13 (see REPORT): W={0..10} complete minus F={01,23};
a=11 adjacent to ports 4,5,6; b=12 adjacent to ports 7,8,9; vertex 10 is the single generic vertex."""
n=13
adj=[set() for _ in range(n)]
def add(u,v): adj[u].add(v); adj[v].add(u)
F={(0,1),(2,3)}
for u in range(11):
    for v in range(u+1,11):
        if (u,v) not in F: add(u,v)
for p in (4,5,6): add(11,p)
for p in (7,8,9): add(12,p)
m=sum(len(a) for a in adj)//2
bits=[]
for j in range(1,n):
    for i in range(j): bits.append(1 if j in adj[i] else 0)
while len(bits)%6: bits.append(0)
s=chr(n+63)
for k in range(0,len(bits),6):
    v=0
    for b in bits[k:k+6]: v=v*2+b
    s+=chr(v+63)
print(s)
import sys
print('edges',m,'M(13)=',(n-2)*(n-3)//2+4,'degrees',sorted(len(a) for a in adj),file=sys.stderr)
