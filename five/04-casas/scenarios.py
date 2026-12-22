"""Witness scenarios. Index i means derivative order 12-i. 0=multiple, 1=centroid."""
from profiles import profiles,coefficients
from collections import Counter
from initial import initial
def well(w):
    return w[3]!=w[9] and w[4]!=w[8]
def cases(S,lo=0,hi=7):
    w=[0,1]
    def gen(i,n):
        if n>hi or n+11-i<lo:return
        if i==11:
            if lo<=n<=hi and well(w):yield tuple(w)
            return
        for a in ([1] if i in S else [0,*range(2,n+3)]):
            if (i==8 and w[4]==a) or (i==9 and w[3]==a):continue
            w.append(a);yield from gen(i+1,max(n,a-1));w.pop()
    yield from gen(2,0)
def pat(w):return tuple(i for i in range(2,11) if w[i]==1)
def name(w):return ''.join(map(str,w[2:]))
def parse(t):return (0,1)+tuple(map(int,t))
def count(w):return max(w)-1
def active():
    return [s for s in profiles() if next(cases(s),None)]
def allcases(lo=0,hi=7):
    for s in active():yield from cases(s,lo,hi)
if __name__=='__main__':
    cs=Counter()
    for s in active():
        counts=Counter(count(w) for w in cases(s))
        cs.update(counts)
        print(''.join('1' if i in s else '.' for i in range(2,11)),coefficients(s)[max(s)]%11,initial(s),[counts[j] for j in range(8)])
    print(len(active()),cs,sum(cs.values()))
