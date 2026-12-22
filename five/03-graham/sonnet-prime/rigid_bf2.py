import sys
from math import gcd, isqrt
sys.path.insert(0,'.')
from rigid_bf import config_exists, flexible
Hmax=int(sys.argv[1]); badA=badB=tested=found=0
for H in range(4,Hmax+1):
    gmax=int((1-2**-0.5)*H-1e-9)
    gA=isqrt(H)-1                      # (g+1)^2<=H
    for a in range(H-gmax,H+1):
        for b in range(a+1,H+1):
            if gcd(a,b)!=1: continue
            tested+=1
            cfg=config_exists(a,b,H)
            fl=flexible(a,H) or flexible(b,H)
            if cfg: found+=1
            if cfg and a>=H-gA: badA+=1; print('A FAIL',H,a,b,cfg)
            if bool(cfg)!=bool(fl): badB+=1; print('B FAIL',H,a,b,cfg,fl)
print('tested',tested,'configs',found,'A-fail',badA,'B-fail',badB)
