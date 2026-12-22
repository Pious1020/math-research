from marked import *
import time

@cache
def patterns(full):
    qs=[Q6[i] for i in full]
    r=4-2*len(qs)
    if len(qs)==2 and len(set(qs[0])&set(qs[1]))>2:return ()
    avail=set(range(20))
    for i in full:avail.difference_update(in6[i])
    tests=[]
    for n in [4,5]:
        for sub in C(range(6),n):
            budget=n-2-sum(max(0,len(set(q)&set(sub))-2) for q in qs)
            a=join(T6.index(s) for s in C(sub,3))
            if budget<r:tests.append((budget,a))
    return tuple(x for k in range(r+1) for t in C(sorted(avail),k)
            for x in [join(t)] if all((x&a).bit_count()<=b for b,a in tests))

def base_laws(code,out,fixed):
    pat=sorted(set(code)-{-1,-2})
    one=sum(1<<i for i,x in enumerate(code) if x==-2)
    groups=[(join(i for i,x in enumerate(code) if x==p),truth[p]) for p in pat]
    def visit(k,word,mask):
        if k==len(groups):
            out[T[word]]|=mask
            return
        raw,U=groups[k]
        visit(k+1,word|raw,mask&U)
        visit(k+1,word,mask&~U)
    visit(0,one,ALL)

@cache
def law(fr):
    bad=[0]*68
    for full in C(range(15),len(fr)):
        if not patterns(full):continue
        m=0
        for i,(bit,flag) in zip(full,fr):
            m+=sum(1<<in6[i][j] for j in inds(flag))
        for x in patterns(full):
            P=list(mixed(m|x,in6))
            for i,(bit,flag) in zip(full,fr):P[i]=-1-bit
            assert all(y in truth or y<0 for y in P)
            base_laws(P,bad,full)
    return bad

def solve(t,mod):
    for possible,data in choices(t,mod):
        a,b,u,v,p,q=data
        X=possible&~law(())[t]
        if not X:continue
        fs=sorted(set(((u[0],p),(v[0],q))))
        for r in (1,2):
            for P in product(fs,repeat=r):
                X &=~law(P)[t]
                if not X:break
            if not X:break
        if X:
            return (next(inds(X)),*data)
def main():
    start=time.time()
    print('preparing',len(patterns(())),flush=True)
    law(())
    print('no-full', [i for i,q in enumerate(law(())) if q!=ALL])
    ans={}
    for t in range(60):
        row=solve(t,'all') or solve(t,'personal')
        if row:
            print(t,row,round(time.time()-start,2),flush=True)
            ans[t]=row
    print('total',len(ans),sorted(ans), sorted(set(range(60))-ans.keys()))
    (H/'rules.json').write_text(json.dumps(ans))
if __name__=='__main__':main()
