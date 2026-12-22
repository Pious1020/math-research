"""Independent annealing chains for every k. Save ties and the closest strict cases."""
import argparse, json, math
import numpy as np
from pathlib import Path

def bits(a):
    return hex(sum(int(x)<<i for i,x in enumerate(a[np.triu_indices(len(a),1)])))

def threshold(a):
    while len(a):
        d=a.sum(1)
        ix=np.where((d==0)|(d==len(a)-1))[0]
        if not len(ix):return False
        keep=np.arange(len(a))!=ix[0]
        a=a[keep][:,keep]
    return True

def run(n,seed,steps,reps):
    rng=np.random.default_rng([seed,n])
    ks=np.tile(np.arange(1,n+1),reps)
    ix=np.arange(len(ks))
    u,v=np.triu_indices(n,1)
    tri=ks*(ks+1)//2
    top=np.full((3,n),-np.inf)
    winners={}
    tested=tiny=positive=0
    for cycle in range(4):
        p=rng.uniform(.08,.92,(len(ks),1,1))
        a=np.triu((rng.random((len(ix),n,n))<p).astype(np.int8),1)
        a+=a.transpose(0,2,1).copy()
        prev=np.full(len(ix),-np.inf)
        for t in range(steps):
            b=a.copy()
            for _ in range(1+int(t%9==8)):
                e=rng.integers(len(u),size=len(ix))
                b[ix,u[e],v[e]]^=1
                b[ix,v[e],u[e]]^=1
            lap=-b
            d=b.sum(2)
            lap[:,range(n),range(n)]=d
            vals=np.linalg.eigvalsh(lap)[:,::-1]
            gaps=vals.cumsum(1)[ix,ks-1]-d.sum(1)//2-tri
            tested+=len(ix)
            tiny+=int((abs(gaps)<1e-9).sum())
            positive+=int((gaps>1e-9).sum())
            for j in np.flatnonzero((gaps>top[0,ks-1]+1e-10) |
                     ((gaps< -1e-9)&(gaps>top[1,ks-1]+1e-10)) |
                     ((gaps< -1e-9)&(gaps>top[2,ks-1]+1e-10)) | (gaps>1e-9)):
                k=int(ks[j])
                th=threshold(b[j])
                for h in ([0]+([1]+([2] if not th else []) if gaps[j]< -1e-9 else [])):
                    if gaps[j]>top[h,k-1]+1e-10:
                        top[h,k-1]=gaps[j]
                        winners[h,k]=dict(k=k,m=int(d[j].sum()//2),gap=float(gaps[j]),
                            graph=bits(b[j]),threshold=th,degrees=sorted(map(int,d[j]),reverse=True))
                if gaps[j]>1e-9:
                    raise RuntimeError((n,k,bits(b[j]),gaps[j]))
            temperature=.7*(.0002/.7)**(t/max(steps-1,1))
            take=(gaps-prev)>=temperature*np.log(rng.random(len(ix)))
            a[take]=b[take]
            prev[take]=gaps[take]
    return dict(n=n,seed=seed,steps=steps,reps=reps,tested=tested,tiny=tiny,positive=positive,
        **{label:[w for (h,k),w in sorted(winners.items()) if h==group]
           for group,label in enumerate(['best','strict','non_threshold_strict'])})

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for opt,default in [('lo',11),('hi',16),('seed',781277),('steps',450),('reps',5)]:
        ap.add_argument('--'+opt,type=int,default=default)
    ap.add_argument('--out',type=Path,default=Path('runs'))
    args=ap.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    for n in range(args.lo,args.hi+1):
        r=run(n,args.seed,args.steps,args.reps)
        (args.out/f'{n}-{args.seed}.json').write_text(json.dumps(r,indent=2)+'\n')
        print(n,r['tested'],r['tiny'],max(w['gap'] for w in r['best']),
              max(r['non_threshold_strict'],key=lambda w:w['gap']),flush=True)
