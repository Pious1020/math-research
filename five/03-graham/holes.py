"""Check the exceptional heights left by the prime interval tiling."""
from math import isqrt
from itertools import combinations
from divisors import previous,isprime
from clique import solve
from pathlib import Path
import json

def square_splits(t,H):
    # x*y=t*t with 1<=x<y<=H
    return [(t*t//y,y) for y in range(t+1,H+1) if (t*t)%y==0]

def check(H):
    p=previous(H);lo=p-H
    assert p>H and isprime(p) and 2*lo**2>H**2
    skipped=[];tested=0
    for a in range(lo,p//2+1):
        b=p-a
        assert a+b==p and a<b<=H
        ab=square_splits(a,H)+square_splits(b,H)
        if ab:
            # A repeated type would contain a prime in (H/2,H].
            r=next(t for t in (a,b) if 2*t>H and isprime(t))
            skipped.append([a,b,r,ab])
        tested+=1
    return dict(H=H,p=p,types=tested,banned=skipped)

def main():
    lines=Path('verified.log').read_text().splitlines()
    assert lines[0]=='verified 5960845 primes' and lines[-1]=='end 2219999999999'
    small=[]
    for H in range(1,16):
        row=solve(H);assert row['counterexample']==[]
        small.append(row)
    holes=[check(int(line.split()[1])) for line in lines[1:-1]]
    assert len(holes)==20
    print('small',len(small),'holes',len(holes),'types',sum(r['types'] for r in holes))
    print('banned',[(r['H'],r['banned']) for r in holes if r['banned']])
    Path('exceptions.json').write_text(json.dumps(dict(small=small,holes=holes),indent=2)+'\n')
if __name__=='__main__':main()
