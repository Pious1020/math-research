import sys
from math import gcd
sys.path.insert(0, '.')
from rigid_bf import flexible, config_exists

def smin(H):
    s = 0
    while H - s >= 1:
        if flexible(H - s, H):
            return s
        s += 1
    return None

# cross-check C++ s_min against direct definition (spot values from sweep output table)
tab = {16:4,17:5,18:6,25:5,36:6,48:12,60:18,61:19,62:20,63:21,64:8,100:None}
for H,v in tab.items():
    s = smin(H)
    print(H, 'direct s_min', s, 'sweep', v)

# exceptional H: list flexible t in window, and configs of type containing them
def primes_upto(n):
    c = bytearray(n+1); out=[]
    for i in range(2,n+1):
        if not c[i]:
            out.append(i)
            for j in range(i*i,n+1,i): c[j]=1
    return out
P = primes_upto(3000)
for H in (677,678,679):
    p = max(q for q in P if q <= 2*H+1)
    g = 2*H - p
    fl = [(t, flexible(t,H)) for t in range(H-g, H+1) if flexible(t,H)]
    print('H',H,'p',p,'g',g,'flexible in window',fl)
    for t,_ in fl:
        a, b = sorted((t, p-t))
        if b <= H and a >= p-H:
            print('   type',(a,b),'configs (x,y):', end=' ')
            # enumerate all configs
            res=[]
            from math import gcd
            for x in range(2,H+1):
                for y in range(1,x):
                    if gcd(x,y)!=1: continue
                    e=[a*x,b*x,a*y,b*y]
                    if len(set(e))<4: continue
                    if all(max(e[i],e[j])//gcd(e[i],e[j])<=H for i in range(4) for j in range(i+1,4)):
                        res.append((x,y))
            print(res)
