"""Exact witness exclusion by projective reduction at a prime q > 12."""
from weighted import *
def field_code(w,q=32003,algorithm='std',method='two',order=None):
    eq=rems(w,True,order)
    if not all(eq):raise ValueError(w)
    x=[f'x{i}' for i in range(2,max(w)+1)]
    aff=[];at_inf=[];homog=[]
    for f in eq:
        d=max(map(sum,f))
        e0=[];e1=[];e2=[]
        for e,c in f.items():
            if c%q==0:continue
            term=str(c%q)+monom(e)
            e0.append(term)
            if sum(e)==d:e1.append(term)
            e2.append(term+('*z^'+str(d-sum(e)) if sum(e)<d else ''))
        aff.append('+'.join(e0) or '0')
        at_inf.append('+'.join(e1) or '0')
        homog.append('+'.join(e2) or '0')
    var=x+(['z'] if method=='hom' else [])
    p=f'ring R={q},({",".join(var)}),dp;\n'
    if method=='hom':
        p+='ideal I='+','.join(homog)+f';\nideal J={algorithm}(I); print("{name(w)} "+string(vdim(J))+" "+string(size(J)));\n'
    elif method=='two':
        p+='ideal I='+','.join(at_inf)+f';\nideal J={algorithm}(I); print("{name(w)} INF "+string(vdim(J))+" "+string(size(J)));\n'
        p+='ideal A='+','.join(aff)+f';\nideal B={algorithm}(A); print("{name(w)} AFF "+string(vdim(B))+" "+string(size(B)));\n'
    return p+'kill R;\n'
if __name__=='__main__':
    print('option(redSB);')
    for t in sys.argv[3:]:print(field_code(parse(t),algorithm=sys.argv[1],method=sys.argv[2]))
    print('quit;')
