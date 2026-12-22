"""Newton subdivision for the least 11-adic valuation among the free labels."""
from weighted import *
from itertools import combinations
def slopes(f):
    b={}
    for e,c in f.items():
        j=sum(e)
        b[j]=min(b.get(j,100),valuation(c))
    pairs=sorted(b.items())
    for (i,a),(j,c) in combinations(pairs,2):
        if a<=c:continue
        t=Fraction(a-c,j-i)
        if all((a-c)*(k-i)+(d-a)*(j-i)>=0 for k,d in pairs):yield t
def bounds(w):
    forms=rems(w,False)
    lam=scale(w)
    pts=sorted({lam}|{s for f in forms for s in slopes(f) if s>lam})
    for i,l in enumerate(pts):
        yield l,True
        yield (pts[i+1]+l)/2 if i+1<len(pts) else l+1,False
def chart(w,sl,critical,eq=None):
    if eq is None:eq=rems(w,False)
    x=[f'x{i}' for i in range(2,max(w)+1)]
    v=','.join(x)
    strsl=f'{sl.numerator}/{sl.denominator}'
    prefix=f'{name(w)} {strsl} {int(critical)}'
    p=f'ring R=11,({v}),dp;\n'
    p+='ideal I='+','.join(expand(f,sl) for f in eq)+';\n'
    p+='ideal J=std(I);int h=vdim(J); int a=(h<0);\n'
    if critical:
        p+='if(h>0){int k; int l; poly b; for(k=1;k<=nvars(R);k++){b=reduce(var(k),J);for(l=1;l<h&&b!=0;l=l*2){b=reduce(b^2,J);}if(b!=0){a=1;break;}}kill k,l;}\n'
    p+=f'print("{prefix} "+string(h)+" "+string(a));kill h,a,R;\n'
    return p
def pending(q='weighted1.log'):
    for t,v,n in map(str.split,open(q)):
        if int(v):yield parse(t)
if __name__=='__main__':
    print('option(redSB);')
    for w in (map(parse,sys.argv[1:]) if len(sys.argv)>1 else pending()):
        eq=rems(w,False)
        for s,b in bounds(w):print(chart(w,s,b,eq))
    print('quit;')
