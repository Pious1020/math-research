"""First 11-adic leading-system computation. Lifting is treated separately."""
from scenarios import *
from math import comb
import sys
def add(t):return '+'.join(t) or '0'
def mults(w,j):
    # complete homogeneous polynomials of degree j can be made iteratively
    return
def initial_data(s):
    if coefficients(s)[max(s)]%11==0:return None
    m=max(s)
    a=coefficients(s)[m]%11
    return m,a,initial(s)
def lower_code(w):
    S=pat(w); r=count(w)
    m,a,lin=initial_data(S)
    var=['0','1']+[f'x{i}' for i in range(2,r+2)]
    y=[var[v] for v in w]
    c=[f'poly b{m}={a};']
    for i in range(m+1,11):
        c.append(f'poly b{i}=-('+add(f'{comb(i,j)%11}*b{j}*{y[i]}^{i-j}' for j in range(m,i))+');')
    f=['0']*10;f[9]='-1'
    for i in range(m,11):f[10-i]=f'{comb(12,i)//11%11}*b{i}'
    # Q = -x^9+sum binom(12,i)/11 b_i x^(10-i). Divide by each monic linear factor.
    c.append('poly h='+add(f'{v}*{y[i]}' for i,v in lin.items())+';')
    rem=['h']
    for j in range(2,r+2):
        g=[f[-1]]
        for i in range(len(f)-2,-1,-1):
            lab=f'q{j}x{i}'
            c.append(f'poly {lab}={var[j]}*({g[-1]})+({f[i]});')
            g.append(lab)
        rem.append(g.pop());f=g[::-1]
    c.append('ideal I='+','.join(rem)+';')
    return '\n'.join(c)
def job(w,cmd='std'):
    r=count(w)
    ring=','.join(f'x{i}' for i in range(2,r+2))
    return f'ring R=11,({ring}),dp;\n'+lower_code(w)+f'\nideal J={cmd}(I); print("{name(w)} "+string(vdim(J))+" "+string(size(J))); kill R;\n'
if __name__=='__main__':
    lo=int(sys.argv[1]);hi=int(sys.argv[2])
    print('option(redSB);')
    for w in allcases(lo,hi):
        if initial_data(pat(w)):
            print(job(w,sys.argv[3] if len(sys.argv)>3 else 'std'))
    print('quit;')
