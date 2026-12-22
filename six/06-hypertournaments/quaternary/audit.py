"""Second implementation. No imports of the main checker or its tables.

Evaluate each parameter triple individually. Logarithms of positive integers
are bracketed on a 1/32 grid by powering and taking exact bit lengths.
Then round each whole term upwards to a power of two.
"""
from math import factorial as fact, comb as choose
from functools import lru_cache

PREC = 32
UNIT = 1 << 80


def demand(x, label):
    if not x:
        raise ArithmeticError(label)


@lru_cache(None)
def loghi(n):
    return (n**PREC-1).bit_length()


@lru_cache(None)
def loglo(n):
    return (n**PREC).bit_length()-1


@lru_cache(None)
def group(t):
    if t==1:
        return 1
    possible = [group(d)*group(t-d) for d in range(1,t//2+1)]
    if t%2:
        possible.append(t*group((t-1)//2)**2)
    return max(possible)


def evaluate(h,m,w):
    special = h==3 and m in (11,12)
    # (m)_h^2 / (h! (h-1)!) = h * binom(m,h)^2
    n0 = (h*choose(m,h)**2) << choose(m,h-1)
    n = 2*n0 if special else n0+(n0+63)//64
    # Require more than .99 times the limiting good count.
    shrink = 2*m-1 if h==2 else 2**(m-1)
    demand(100*m*shrink<=n,('size',h,m))
    if special:
        demand(n>2900*5*m*2**choose(m,2) and n<2**90,'tails')
    v = (m+1)**h
    b = max(1,choose(w-1,h)-((w**w)-1).bit_length()-(24 if h==2 else 240))
    subtotal = 0
    nterms = 0
    # Base and root labels are always counted separately.
    for root in range(1 if w==m+1 else 0,2):
        free_link = special and root
        x = h if free_link else h+1
        if root:
            labels = 2*fact(w+1) if free_link else 2*(w+1)*(
                group(w) if h==2 else w*group(w-1))
        else:
            labels = fact(w)
        prefix = loghi(labels)+loghi(1+v)+PREC*(b+w-m)
        for L in range(h,m+1):
            d = w-L
            if L==h:
                overlaps = [x]  # dummy, use no distinguished block
            else:
                overlaps = range(max(0,x-d),h+1)
            emax = min(d-1,L-h)
            # Count covered tuples by using up h-subsets outside L.
            cov = choose(L,h+1) + (choose(w,h)-choose(L,h))*emax//(h+1)
            if h==2:
                cov = min(cov,choose(L,3)+choose(d,2)*min(d+1,L)//3)
            for j in overlaps:
                if L==h:
                    seed, index, coeff = x,0,0
                    inside = 0
                else:
                    seed,index = x+L-j,h-j
                    coeff = (loghi(choose(x,j)) + loghi(choose(m-h,L-h))
                             -loglo(fact(h-j))-loglo(choose(L-j,h-j)))
                    s = x-j
                    if h==2:
                        inside = choose(s,3)+choose(s,2)
                    else:
                        inside = choose(s,4)+2*choose(s,3)+choose(s,2)*L//2
                bound = w-seed if L>h and m<13 else 0
                for p in range(bound+1):
                    if p:
                        coeff += loghi(choose(w-p,h)*(m-h))
                    covered = cov
                    if m<13 and L>h:
                        through = p*emax*choose(w-1,h-1)//h
                        covered = min(cov,choose(L,h+1)+inside+through)
                    free = choose(w,h+1)-covered
                    demand(free>0,(h,m,w,L,p))
                    ext = w-seed-p
                    charge = prefix+coeff+(index+ext)*loghi(n)-loglo(fact(ext))
                    charge -= PREC*free
                    exp = free-1
                    if free_link:
                        exp += choose(w,h)
                        for i in range(seed,min(w-p,m+1)):
                            charge -= PREC*(choose(i,h-1)-1)
                    # Use log2(alpha) <= 3/(2v), without rounding this
                    # part until the whole term has been assembled.
                    power = -((-2*v*charge-3*PREC*exp)//(2*v*PREC))
                    subtotal += 1 << max(0,80+power)
                    nterms += 1
    return subtotal,nterms


def main():
    total = cases = 0
    for h in (2,3):
        peak = (-1,)
        for m in range(11,79):
            for w in range(m+1,80):
                num,k = evaluate(h,m,w)
                peak = max(peak,(num,m,w))
                demand(num<=UNIT,(h,m,w,num,UNIT))
                total += k
                cases += 1
        print('h',h,'peak numerator, m, w',peak)
    print('Common denominator',UNIT)
    print('Parameter triples',cases,'individual terms',total,'PASS')


if __name__=='__main__':
    main()
