import sys, json, time
from ilp_pairs import *
P=int(sys.argv[1]); E=int(sys.argv[2]); out=sys.argv[3]; tl=float(sys.argv[4]) if len(sys.argv)>4 else 60
ks=[int(x) for x in sys.argv[5].split(',')] if len(sys.argv)>5 else range(1,7)
U=Universe(P,E)
print('universe',len(U.S),'primes',sum(len(v) for v in U.items.values()),'items',flush=True)
res={}
try: res=json.load(open(out))
except Exception: pass
for k in ks:
    for h in range(1,65):
        key=f'{h},{k}'
        if key in res and res[key][0]=='ok': continue
        t=time.time()
        r=solve(U,h,k,timelimit=tl)
        if r is None: res[key]=['skip']; continue
        st,pr=r
        if st=='ok':
            A,B=pr
            assert check_pair(A,B,h,k)
            res[key]=['ok',str(A),str(B)]
        else: res[key]=[st]
        print(key,res[key][0],(res[key][1:] if st=='ok' else ''),round(time.time()-t,1),flush=True)
    json.dump(res,open(out,'w'))
