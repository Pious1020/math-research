"""If all later witnesses have strictly higher valuation, rescale them again."""
from weighted import *
from profiles import coefficients
from collections import Counter
def tail(w):
    m=max(pat(w))
    if coefficients(pat(w))[m]%11==0:return ()
    lab=[0]
    for v in w[m+1:]:
        if v not in lab:lab.append(v)
    return tuple(lab[1:])
def tail_key(w):
    t=tail(w);m=max(pat(w))
    if t:return tuple(t.index(v)+1 if v else 0 for v in w[m+1:])
    return ()
def tail_code(k):
    # normalized reduction is a CA polynomial of degree d over the residue field.
    r=max(k)
    d=len(k)+2
    x=['0']+[f'z{i}' for i in range(1,r+1)]
    s=f'ring R=11,({",".join(x[1:])}),dp;\npoly a0=1;\n'
    for i,label in enumerate(k,1):
        s+=f'poly a{i}=-('+'+'.join(f'{comb(i,j)%11}*a{j}*{x[label]}^{i-j}' for j in range(i))+');\n'
    F=[f'{comb(d,i)%11}*a{i}' for i in range(1+max(i for i,l in enumerate(k,1) if l))]
    eq=[]
    for j in range(1,r+1):
        Q=[F[0]]
        for i,b in enumerate(F[1:],1):
            c=f'v{j}d{i}'
            s+=f'poly {c}=({b})+({Q[-1]})*z{j};\n'
            Q.append(c)
        eq.append(Q.pop());F=Q
    sign=''.join(map(str,k))
    return s+'ideal I='+','.join(eq)+f';ideal J=std(I);print("{sign} "+string(vdim(J)));kill R;\n'
def table():
    return {tuple(map(int,k)):int(v) for k,v in map(str.split,open('tail.log'))}
def tight(w,tab):
    return bool(tail_key(w) and tab[tail_key(w)]>=0)
def leading(w,tab):
    sl=scale(w)
    assert sl.denominator>1
    x=[f'x{i}' for i in range(2,max(w)+1)]
    coords=[f'x{i}' for i in tail(w)] if tight(w,tab) else x
    eq=rems(w,False)
    p=f'ring R=11,({",".join(x)}),dp;\n'
    p+='ideal I='+','.join(expand(f,sl) for f in eq)+';\n'
    p+='ideal J=std(I);int h=vdim(J); int a=(h<0);\n'
    p+='ideal T='+','.join(coords)+';\n'
    p+='if(h>0){int k; int l; poly b; for(k=1;k<=size(T);k++){b=reduce(T[k],J);for(l=1;l<h&&b!=0;l=l*2){b=reduce(b^2,J);}if(b!=0){a=1;break;}}kill k,l;}\n'
    p+=f'print("{name(w)} {int(tight(w,tab))} "+string(h)+" "+string(a));kill h,a,R;\n'
    return p
if __name__=='__main__':
    print('option(redSB);')
    if len(sys.argv)==1:
        for k in sorted(set(map(tail_key,candidates()))-{()}):print(tail_code(k))
    else:
        tab=table()
        for w in candidates():print(leading(w,tab))
    print('quit;')
