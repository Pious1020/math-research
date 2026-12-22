import sys, json, time
from explicit4 import *
# usage: gen_explicit.py out.json tlimit tmax cellsfile pairs1.json [pairs2.json ...]
out=sys.argv[1]; tl=float(sys.argv[2]); tmax=int(sys.argv[3]); cf=sys.argv[4]; pj=sys.argv[5:]
cells=[tuple(map(int,l.split(','))) for l in open(cf).read().split()]
pairs={}
for f in pj:
    for key,v in json.load(open(f)).items():
        if v[0]=='ok':
            h,k=map(int,key.split(',')); pairs.setdefault((h,k),[]).append((int(v[1]),int(v[2])))
try: res=json.load(open(out))
except Exception: res={}
for (h,k) in cells:
    key=f'{h},{k}'
    if key in res or (h,k) not in pairs: continue
    for (A,B) in sorted(set(pairs[(h,k)]),key=lambda p:p[0]*p[1])[:3]:
        t=time.time()
        r=solve_pair(A,B,h,k,tmax=tmax,tlimit=tl,bmax=30,ntry=4)
        print(key,A,B,'->',None if r is None else (r['t'],len(str(r['n']))),round(time.time()-t,1),flush=True)
        if r:
            r['n']=str(r['n']); r['forms']=[list(map(str,f)) for f in r['forms']]
            res[key]=r; json.dump(res,open(out,'w')); break
