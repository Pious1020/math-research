"""Decide whether block completions give strong amalgamation for Forb(X), X a 6-vertex 4-HT.
A copy of X in a completed amalgam must meet both new parts. Enumerate all orderings of X
(as the block order B1\\A < A < B2\\A restricted to X) and all cuts; check whether the
crossing 4-sets of X agree with the completion rule."""
import itertools, sys
L=[tuple(c) for c in itertools.combinations(range(6),4)]
IDX={frozenset(c):i for i,c in enumerate(L)}
def inv(t): return sum(1 for i in range(len(t)) for j in range(i+1,len(t)) if t[i]>t[j])
def om(code,t): return ((code>>IDX[frozenset(t)])&1) ^ (inv(t)&1)
types={}
for line in open('types6.txt'):
    p=line.split()
    if p[0]!='LIN': types[int(p[0])]=(int(p[1]),int(p[3]),p[4])
def links(code):
    out=[]
    for u,v in itertools.combinations(range(6),2):
        w=[x for x in range(6) if x not in (u,v)]
        f={(a,b):om(code,(u,v,a,b)) for a,b in itertools.combinations(w,2)}
        cyc=any(f[(a,b)]==f[(b,c)] and f[(a,c)]!=f[(a,b)] for a,b,c in itertools.combinations(w,3))
        out.append(((u,v),'cyclic' if cyc else 'transitive'))
    return out
def consistent(code,rule):
    hits=[]
    for perm in itertools.permutations(range(6)):
        # position i of the block order holds vertex perm[i] of X
        Y=lambda t: om(code,tuple(perm[i] for i in t))
        for i1 in range(1,6):
            for i2 in range(i1,6):
                part=[0 if i<i1 else (1 if i<i2 else 2) for i in range(6)]
                ok=True
                for W in L:
                    if not (any(part[i]==0 for i in W) and any(part[i]==2 for i in W)): continue
                    if rule=='L0': want=(Y(W)==0)
                    elif rule=='L1': want=(Y(W)==1)
                    else:
                        cp=[(a,b) for a,b in itertools.combinations(W,2) if {part[a],part[b]}=={0,2}]
                        u,v=min(cp); rest=[x for x in W if x not in (u,v)]
                        want=(Y((u,v)+tuple(rest))==(0 if rule=='P0' else 1))
                    if not want: ok=False; break
                if ok: hits.append((perm,i1,i2))
    return hits
t=int(sys.argv[1]) if len(sys.argv)>1 else 59
code,pc,sub=types[t]
print('type',t,'code',code,'pc',pc,'5-subset d-values',sub)
print('pair links:',[(p,s) for p,s in links(code) if s=='transitive'])
for rule in ('L0','L1','P0','P1'):
    h=consistent(code,rule); print('rule',rule,'consistent embeddings:',len(h), h[:2])
