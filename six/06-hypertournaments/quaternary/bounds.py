"""Upper bounds for the two packing constructions. Uses integer arithmetic only."""
from fractions import Fraction
from math import comb as C, factorial as fact, perm as falling
from collections import Counter

SCALE = 1 << 48
STOP = 80


def ceildiv(a, b):
    return (a+b-1)//b


def size(h, m):
    """Includes the extra point used to preclude identification."""
    a, b = (2, 1) if h == 3 and m <= 12 else (65, 64)
    return ceildiv(a*falling(m, h)**2 << C(m, h-1),
                   b*fact(h)*fact(h-1))


def bits(h, w):
    # At most 2**bits(h,w) types on w+1 points.
    return max(1, C(w-1,h) - (w**w-1).bit_length() - {2:24, 3:240}[h])


def aut_bounds(n):
    b = [1, 1]
    for i in range(2,n+1):
        b.append(max([b[k]*b[i-k] for k in range(1,i)]
                     + [i*b[i//2]**2*(i%2)]))
    return b


AUT = aut_bounds(STOP)


def free(h, w, l):
    d = w-l
    lo = C(w,h+1)-C(l,h+1)-min(l-h,d-1)*(C(w,h)-C(l,h))//(h+1)
    if h == 2:
        lo = max(lo, C(w,3)-C(l,3)-min(l,d+1)*C(d,2)//3)
    return lo


def terms(h, m, w, x, pivots=False, random_links=False):
    """Yield (incidence coefficient, exponent of N, base bits, link bits, index).
    For random links, link bits include the loss of one bit for each
    step at which the weighted continuation bound 2N is used.
    """
    def credit(a,b):
        # Initial set of size a, grows to b excluding all pivots.
        if not random_links:
            return 0
        r = max(a, min(b, m+1))
        return C(r,h)-C(a,h)-(r-a)

    yield Fraction(1, fact(w-x)), w-x, C(w,h+1), credit(x,w), (h,0,0)
    for l in range(h+1,m+1):
        d = w-l
        F = free(h,w,l)
        for j in range(max(0,x-d),h+1):
            s = x-j
            K = Fraction(C(x,j)*C(m-j,l-j),fact(h-j)*C(m-j,h-j))
            if h == 2:
                internal = C(s,2)+C(s,3)
            else:
                internal = C(s,2)*l//2+2*C(s,3)+C(s,4)
            for p in range(d-s+1 if pivots else 1):
                if p:
                    K *= C(w-p,h)*(m-h)
                f = F
                if pivots:
                    loss = internal + p*min(l-h,d-1)*C(w-1,h-1)//h
                    f = max(F, C(w,h+1)-C(l,h+1)-loss)
                assert f > 0
                yield K/fact(d-s-p), d+h-x-p, f, credit(l+s,w-p), (l,j,p)


def check(h,m,w, bound_m=None):
    """A sufficient bound is <= SCALE. If bound_m is set, the check
    simultaneously covers all m' in [bound_m,m] using monotonicity.
    """
    N = size(h,m)
    low = bound_m or m
    assert 11 <= low <= m < w
    v = (low+1)**h
    A = (m+1)**h+1
    if low < m:
        assert low >= 13 and m == w-2
    labels = (w+1)*falling(w,h-2)*AUT[w-h+2]
    base = fact(w) if w >= m+2 else 0
    links = (h==3 and m<=12)
    powers = [1]
    for i in range(w):
        powers.append(powers[-1]*N)
    cap = bits(h,w)
    total = 0
    count = 0
    worst = (0, ())
    if links:
        # Rooted events are charged to any fixed triple. For base
        # events we instead fix the incident free quadruple.
        jobs = [(h,2*fact(w+1),True,True)]
        if base:
            jobs.append((h+1,base,True,False))
    else:
        jobs = [(h+1,base+2*min(labels,fact(w+1)),m<=12,False)]
    for x,mult,piv,rand in jobs:
        for K,e,F,J,key in terms(h,m,w,x,piv,rand):
            assert F>=1 and e>=0 and J>=0
            # alpha**(F+C(w,h)-1) for random links would overcharge the
            # random bits. We only need alpha on the credited subset,
            # whose size before the factor 2 per step is at most C(w,h).
            exp = F-1+(C(w,h) if rand else 0)
            loss = ceildiv(3*exp,2*v)
            shift = cap + w-low + loss - F-J
            a = K.numerator*mult*A*SCALE
            b = K.denominator
            # An elementary bit-length bound skips negligible terms
            # before constructing high powers.
            if a.bit_length()+powers[e].bit_length()+shift < b.bit_length():
                u = 1
            else:
                u = ceildiv((a*powers[e]) << max(0,shift), b << max(0,-shift))
            total += u
            count += 1
            worst = max(worst,(u,(x,*key,F,J)))
    return total,count,worst


def main():
    counts = Counter()
    peak = {}
    checks = 0
    for h in [2,3]:
        for w in range(12,STOP):
            schedules = [(m,None) for m in (11,12) if m<w]
            if w>=14:
                schedules.append((w-1,None))
            if w>=15:
                schedules.append((w-2,13))
            for m,low in schedules:
                result,n,detail = check(h,m,w,low)
                key = (h,m if m<13 else 'large')
                counts[key] += n
                checks += m-(low or m)+1
                peak[key] = max(peak.get(key,(-1,)),(result,m,w,detail))
                assert result<=SCALE,(h,m,w,result,SCALE,detail)
    for key in counts:
        print('h, m',key,'terms',counts[key],'maximum numerator, m, w, largest term',
              peak[key])
    print('Denominator',SCALE,'covered triples (h,m,w)',checks,'PASS')


if __name__=='__main__':
    main()
