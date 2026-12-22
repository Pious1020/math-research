from weighted import *
def code(w,sl=None):
    if sl is None:sl=scale(w)
    x=[f'x{i}' for i in range(2,max(w)+1)]
    pre=[]; h=[];u=[]
    for i,f in enumerate(rems(w,False)):
        g=expand(f,sl,2).split('+')
        g0='+'.join(a for a in g if '*t' not in a) or '0'
        g1='+'.join(a[:-4] for a in g if a.endswith('*t^1')) or '0'
        h.append('f'+str(i));u.append('u'+str(i))
        pre.append(f'poly {h[-1]}={g0};poly {u[-1]}={g1};')
    p=f'ring R=11,({",".join(x)}),dp;\n'+'\n'.join(pre)+'\nideal I='+','.join(h)+';\n'
    p+='ideal J=std(I); matrix A=jacob(I); matrix B['+str(len(h))+'][1]='+','.join(u)+'; \n'
    p+='poly b0=1;\n'
    n=len(h)
    for m in range(1,1<<n):
        terms=[]
        for j in range(n):
            if m&(1<<j):
                entry=f'A[{m.bit_count()},{j+1}]' if j+1<n else f'B[{m.bit_count()},1]'
                sgn='-' if (m>>(j+1)).bit_count()%2 else '+'
                terms.append(f'{sgn}b{m^(1<<j)}*{entry}')
        p+=f"poly b{m}=reduce(0{''.join(terms)},J);\n"
    p+='poly g=b'+str((1<<n)-1)+';ideal K=std(J+ideal(g)); int h=vdim(K); int a=(h<0);\n'
    p+='if(h>0){int k;int l;poly q;for(k=1;k<=nvars(R);k++){q=reduce(var(k),K);for(l=1;l<h&&q!=0;l=l*2){q=reduce(q^2,K);}if(q!=0){a=1;break;}}kill k,l;}\n'
    p+='print("'+name(w)+' '+str(sl)+' "+string(vdim(J))+" "+string(h)+" "+string(a));kill h,a,R;\n' 
    return p
if __name__=='__main__':
    print('option(redSB);')
    for t in sys.argv[1:]:print(code(parse(t)))
    print('quit;')
