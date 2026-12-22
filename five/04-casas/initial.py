from profiles import *
def initial(S):
    a=coefficients(S)
    w={i:0 for i in range(2,11) if i not in S}
    for t in w:
        da=[0,0]
        for i in range(2,11):
            if i in S:da.append(-sum(comb(i,j)*v for j,v in enumerate(da)))
            else:da.append(-i*a[i-1] if t==i else 0)
        w[t]=sum((comb(12,i)//11)*da[i] for i in range(2,11))%11
    return {k:v for k,v in w.items() if v}
if __name__=='__main__':
    for S in sorted(profiles(),key=lambda s:(max(s),len(s))):
        a=coefficients(S);m=max(i for i in S if a[i]%11)
        print(''.join(str(i) if i in S else '.' for i in range(2,11)),len(S),m,'*' if m!=max(S) else '',initial(S))
