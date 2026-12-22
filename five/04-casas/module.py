from weighted import *
def module_code(w,ext,center=True):
    sl=scale(w)
    N=sl.denominator;u=sl.numerator
    prec=min(ext,N); assert prec>=1
    x=[f'x{i}' for i in range(2,max(w)+1)]
    code=[]
    mods=[]
    for j,f in enumerate(rems(w,center=center)):
        if not f:continue
        wt={e:u*sum(e)+N*valuation(c) for e,c in f.items()}
        base=min(wt.values())
        groups=[[] for _ in range(prec)]
        for e,c in f.items():
            k=wt[e]-base
            if k<prec: groups[k].append(str(c//(11**valuation(c))%11)+monom(e))
        eq=[]
        for k,terms in enumerate(groups):
            if terms:
                v=f'a{j}t{k}'
                code.append(f'poly {v}='+'+'.join(terms)+';')
                eq.append(v)
            else:eq.append('0')
        for k in range(prec):
            mods.append('['+','.join(k*['0']+eq[:prec-k])+']')
    return (f'ring R=11,({",".join(x)}),(c,dp);\n'+'\n'.join(code)+'\nmodule M='+','.join(mods)+
            ';\nmodule J=std(M); print("'+name(w)+' "+string(int(reduce(gen('+str(prec)+'),J)!=0))+" "+string(size(J))); kill R;\n')
if __name__=='__main__':
    print('option(redSB);')
    prec=int(sys.argv[1])
    for w in map(parse,sys.argv[2:]):
        print(module_code(w,prec))
    print('quit;')
