"""Complete mixed triples of the two-layer witnesses by SAT. Only for discovery."""
from module import flat,omega,types,it,here
from pysat.solvers import Cadical195
from functools import cache
from collections import defaultdict
import sys,json,time


@cache
def pat(c,x,y):
    r=[i for i in range(6) if i not in (x,y)]
    t={(-j-1,)+q:omega(c,6,a,*(r[i] for i in q)) for j,a in enumerate((x,y)) for q in it.combinations(range(4),2)}
    t.update({q:omega(c,6,*(r[i] for i in q)) for q in it.combinations(range(4),3)})
    return t


@cache
def orbit(c):
    return {sum(omega(c,6,*q)<<i for i,q in enumerate(it.combinations(p,3))) for p in it.permutations(range(6))}


@cache
def projected(c,mask):
    d=defaultdict(list)
    for h in orbit(c):d[h&mask].append(h)
    return d


def build(c,top,kids,extra=False,coarse=False):
    outer=pat(c,*top)
    inner=[pat(c,*q) for q in kids]
    n=16+int(extra)
    fixed={}
    ids={}
    U=(1<<20)-1
    T=tuple(it.combinations(range(6),3))
    # Fixed triple bits are 0 and 1. Free variables have id >= 2.
    def allocate(triple):
        if triple not in ids:ids[triple]=len(ids)+2
        return ids[triple]
    for a in (-1,-2):
        for tri in it.combinations([a]+list(range(n)),3):
            if tri in fixed:continue
            if tri[-1]==16:
                fixed[tri]=allocate(tri)
                continue
            rows=tuple(x//4 if x>=0 else x for x in tri)
            cols=tuple(x%4 if x>=0 else x for x in tri)
            if len(set(rows))==3:fixed[tri]=outer[rows]
            elif len(set(rows))==1 or rows[0]<0:
                fixed[tri]=inner[rows[1]][cols]
            elif not coarse:fixed[tri]=allocate(tri)
            else:
                i,j,k=tri
                fixed[tri]=allocate((i,j,('g',k//4)) if rows[0]==rows[1] else (('g',i//4),j,k))
    solver=Cadical195()
    if extra:
        # Distinguish the two points using the last base vertex.
        u,v=fixed[-1,0,16],fixed[-2,0,16]
        solver.add_clause([u,v]);solver.add_clause([-u,-v])
    else:
        if all(fixed[-1,i,j]==fixed[-2,i,j] for i,j in it.combinations(range(n),2)):
            return None
    # Generate clauses lazily for just those 6-sets that fail.
    def allsets():
        yield from it.combinations(range(n),6)
        for a in (-1,-2):
            for V in it.combinations(range(n),5):
                yield (a,)+V
    constraints=[]
    for V in allsets():
        terms=[fixed[V[i],V[j],V[k]] for i,j,k in T]
        mask=val=0
        vv=[]
        for i,t in enumerate(terms):
            if t<2:mask|=1<<i;val|=t<<i
            else:vv.append((i,t))
        for bad in projected(c,mask).get(val,()):
            lits={(-v if bad>>i&1 else v) for i,v in vv}
            if any(-v in lits for v in lits):continue
            if not lits:
                solver.delete()
                return None
            solver.add_clause(list(lits))
    solver.conf_budget(20000)
    ok=solver.solve_limited()
    if not ok:
        solver.delete()
        return None
    model=solver.get_model()
    solver.delete()
    def bit(t):
        v=fixed[t]
        return v if v<2 else int(v<=len(model) and model[v-1]>0)
    def bits(a=None):
        return hex(sum(bit((a,)+r if a else r)<<i for i,r in enumerate(it.combinations(range(n),2 if a else 3))))
    return dict(code=c,n=n,top=top,kids=kids,base=bits(),a=bits(-1),b=bits(-2))


def search(c,twin):
    pairs=flat(c,6)
    for coarse in (True,False):
        for top in pairs:
            for x,y in pairs:
                D=build(c,top,[(y,x)]*4,extra=twin,coarse=coarse)
                if D:return D


def main():
    undone=[]
    start=time.time()
    for line in (here/'blowup.txt').read_text().splitlines():
        if len(line.split())>2:continue
        num,kind=line.split()
        c=int(num)
        if len(sys.argv)>1 and num not in sys.argv:continue
        path=here/'special'/f'{c}.json'
        if path.exists():continue
        d=search(c,kind=='twin')
        print(c,"pass" if d else "failed",round(time.time()-start,2),flush=True)
        if not d:undone.append(c)
        else:path.write_text(json.dumps(d)+"\n")
    print("Unsolved",undone)


if __name__=="__main__":main()
