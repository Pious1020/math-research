import sys, json, time
from ilp_pairs import *
P=int(sys.argv[1]); E=int(sys.argv[2]); out=sys.argv[3]; tl=float(sys.argv[4]); cellfile=sys.argv[5]; shard=int(sys.argv[6]); nsh=int(sys.argv[7])
cells=[tuple(map(int,l.split(','))) for l in open(cellfile).read().split()]
cells=cells[shard::nsh]
U=Universe(P,E)
print('universe',len(U.S),'primes',sum(len(v) for v in U.items.values()),'items',flush=True)
res={}
for (h,k) in cells:
    t=time.time()
    r=solve(U,h,k,timelimit=tl)
    st,pr=r
    key=f'{h},{k}'
    if st=='ok':
        A,B=pr; assert check_pair(A,B,h,k); res[key]=['ok',str(A),str(B)]
    else: res[key]=[st]
    print(key,res[key][0],(res[key][1:] if st=='ok' else ''),round(time.time()-t,1),flush=True)
    json.dump(res,open(out,'w'))
