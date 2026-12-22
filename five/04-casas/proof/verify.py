#!/usr/bin/env python3
"""Replay the characteristic-zero degree-12 exclusion. Python 3.10+ and Singular 4.4.
The only inputs are this source and the Singular executable. No stored table is read.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from itertools import combinations, product
import json
from math import comb, isqrt, prod
import os
from pathlib import Path
import subprocess

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

def tag(w):
    return ''.join(map(str,w[2:11]))
def indices(w):
    return tuple(i for i in range(2,11) if w[i]==1)
def constants(S):
    a=[1,-1]
    for i in range(2,11):
        a.append(-sum(comb(i,j)*c for j,c in enumerate(a)) if i in S else 0)
    return a
def profiles():
    for bits in product(range(2),repeat=9):
        S=indices((0,1)+bits)
        if sum(comb(12,j)*c for j,c in enumerate(constants(S)))%121==0:yield S

def residue_patterns(p,j):
    # Translate y_j to 0 and scale y_(12-j) to 1.  Eliminate a_j and a_(12-j)
    # from P(1) before dividing the resulting identity by p.
    b=[comb(12,i) for i in range(12)]
    for i in range(12-j): b[i]-=b[12-j]*comb(12-j,i)
    b[j]=b[12-j]=0
    assert all(c%p==0 for c in b)
    for bits in product((0,1),repeat=11):
        y=(0,)+bits
        if y[j]!=0 or y[12-j]!=1: continue
        a=[1]
        for i in range(1,12):
            a.append(-sum(comb(i,l)*c*y[i]**(i-l) for l,c in enumerate(a))%p)
        if sum((v//p)*c for v,c in zip(b,a))%p==0:
            yield sum(y[i]<<i for i in range(1,12))

def compatible(w,patterns):
    groups=[0]*(1+max(w))
    for i in range(1,12):groups[w[i]]|=1<<i
    mult=12-max(i for i in range(1,11) if w[i])
    for j,masks in patterns:
        for u in masks:
            if any((u&g) not in (0,g) for g in groups):continue
            # The two clusters contain j and 12-j roots counted with multiplicity.
            ones=sum(bool(u&g) for g in groups)+(mult-1)*bool(u&groups[0])
            if ones<=12-j and len(groups)+mult-1-ones<=j:break
        else:return False
    return True

def enumerate_cases():
    patterns=[(j,tuple(residue_patterns(p,j))) for p,j in ((2,8),(3,9))]
    assert [len(a) for j,a in patterns]==[128,96]
    def visit(w):
        i=len(w)
        if i==11:
            u=w+(0,)
            if compatible(u,patterns):yield u
            return
        # Number free witnesses by order of first appearance.
        for v in ([1] if i in S else [0,*range(2,max(w)+2)]):
            if (i==8 and w[4]==v) or (i==9 and w[3]==v):continue
            yield from visit(w+(v,))
    for S in profiles():yield from visit((0,1))

# Sparse integer polynomials.  Label 0 means zero and 1 means the constant one.
def add(terms):
    ans=defaultdict(int)
    for c,f,i,k in terms:
        if k and i==0:continue
        for e,b in f.items():
            out=e if i<2 or not k else e[:i-2]+(e[i-2]+k,)+e[i-1:]
            ans[out]+=c*b
    return {e:b for e,b in ans.items() if b}

def equations(w,divide_center=False):
    assert w[10]!=0 and w[11]==0
    a=[{(0,)*(max(w)-1):1}]
    for i in range(1,11):
        a.append(add((-comb(i,j),f,w[i],i-j) for j,f in enumerate(a)))
    poly=[add([(comb(12,i),f,1,0)]) for i,f in enumerate(a)] # P/X^2, descending
    rem=[]
    for i in range(1,max(w)+1):
        q=[poly[0]]
        for c in poly[1:]:q.append(add([(1,q[-1],i,1),(1,c,1,0)]))
        rem.append(q.pop())
        if i!=1 or divide_center:poly=q
    return rem

def ord11(c):
    assert c
    n=0
    while c%11==0:c//=11;n+=1
    return n

def normalized(f,sl):
    # Substitute X_i=t^a Z_i with t^b=11, then divide by the lowest t power.
    a,b=sl.numerator,sl.denominator
    val={e:ord11(c) for e,c in f.items()}
    wt={e:a*sum(e)+b*v for e,v in val.items()}
    low=min(wt.values(),default=0)
    return [(e,c//11**val[e],wt[e]-low) for e,c in f.items()]

def fmt(terms,p=11):
    def term(c,e):
        return str(c%p)+''.join(f'*x{i}^{j}' for i,j in enumerate(e,2) if j)
    return '+'.join(term(c,e) for e,c in terms if c%p) or '0'

def form(f,sl,k=0):
    assert k<sl.denominator
    return fmt((e,c) for e,c,j in normalized(f,sl) if j==k)

def ring(w,p=11):
    x=','.join('x'+str(i) for i in range(2,max(w)+1))
    return f'ring R={p},({x}),dp;\n'

def tail_key(w):
    m=max(indices(w))
    if constants(indices(w))[m]%11==0:return ()
    labels=[0]
    for v in w[m+1:11]:
        if v not in labels:labels.append(v)
    return tuple(labels.index(v) for v in w[m+1:11])

def tail_job(k):
    d=len(k)+2
    assert k[-1] and d<=7
    x=['0']+['z'+str(i) for i in range(1,max(k)+1)]
    out=[f'ring R=11,({",".join(x[1:])}),dp;', 'poly a0=1;']
    for i,v in enumerate(k,1):
        out.append(f'poly a{i}=-('+'+'.join(
            f'{comb(i,j)}*a{j}*{x[v]}^{i-j}' for j in range(i))+');')
    f=[f'{comb(d,i)}*a{i}' for i in range(d-1)]
    eq=[]
    for j in range(1,max(k)+1):
        q=[f[0]]
        for i,c in enumerate(f[1:],1):
            v=f'g{j}d{i}'
            out.append(f'poly {v}=({q[-1]})*z{j}+({c});')
            q.append(v)
        eq.append(q.pop()); f=q
    lab=''.join(map(str,k))
    out+=['ideal I='+','.join(eq)+';',f'ideal J=std(I);print("{lab} "+string(vdim(J)));kill R;']
    return '\n'.join(out)

def base(w,sl):
    return ring(w)+'ideal I='+','.join(form(f,sl) for f in equations(w))+';\nideal J=std(I);\n'

def nil_test(w,sl,labels):
    # Zero-dimensional quotient.  Powers reducing to zero certify nilpotence.
    out=base(w,sl)+'ideal T='+','.join('x'+str(j) for j in labels)+';\n'
    out+='int h=vdim(J);int a=(h<0);\n'
    out+='if(h>0){int k; int l; poly b;for(k=1;k<=size(T);k++){b=reduce(T[k],J);'
    out+='for(l=1;l<h&&b!=0;l=l*2){b=reduce(b^2,J);}if(b!=0){a=1;break;}}kill k,l;}\n'
    out+=f'print("{tag(w)} "+string(h)+" "+string(a));kill h,a,R;'
    return out

def first_job(w):
    m=max(indices(w))
    labels=sorted(set(w[m+1:11])-{0})
    return nil_test(w,Fraction(1,m-1),labels)

def augmented_job(w):
    # Determinant by Laplace expansion on all subsets, reducing modulo J throughout.
    sl=Fraction(1,4)
    fs=equations(w)
    n=len(fs)
    out=[base(w,sl),'matrix A=jacob(I);',
         f'matrix B[{n}][1]='+','.join(form(f,sl,1) for f in fs)+';','poly b0=1;']
    for mask in range(1,1<<n):
        terms=[]
        for j in range(n):
            if (mask>>j)&1:
                entry=f'A[{mask.bit_count()},{j+1}]' if j+1<n else f'B[{mask.bit_count()},1]'
                sign='-' if (mask>>(j+1)).bit_count()%2 else '+'
                terms.append(f'{sign}b{mask^(1<<j)}*{entry}')
        out.append(f'poly b{mask}=reduce(0{"".join(terms)},J);')
    out.append(f'ideal K=std(J+ideal(b{(1<<n)-1}));')
    out.append(f'print("{tag(w)} "+string(vdim(J))+" "+string(vdim(K)));kill R;')
    return '\n'.join(out)

def breaks(f):
    best={}
    for e,c in f.items():
        d=sum(e)
        best[d]=min(best.get(d,ord11(c)),ord11(c))
    for (j,a),(k,b) in combinations(sorted(best.items()),2):
        sl=Fraction(a-b,k-j)
        if sl>0 and all(c+d*sl>=a+j*sl for d,c in best.items()):yield sl

def det(M):
    if not M:return 1
    return sum((-1)**i*b*det([r[:i]+r[i+1:] for r in M[1:]]) for i,b in enumerate(M[0]) if b)

def integral_jacobian(w,x):
    M=[]
    for f in equations(w):
        row=[0]*(len(x)+1)
        for e,c,j in normalized(f,Fraction(1)):
            if j>=2:continue
            c*=11**j
            row[-1]+=c*prod(z**v for z,v in zip(x,e))
            for i,k in enumerate(e):
                if k:row[i]+=c*k*prod(z**(v-int(i==l)) for l,(z,v) in enumerate(zip(x,e)))
        assert row[-1]%11==0
        row[-1]//=11
        M.append([v%11 for v in row])
    return M

def q_job(w,q):
    # Check the affine chart and then the homogeneous forms on the hyperplane at infinity.
    fs=equations(w,True)
    assert all(fs)
    inf=[];aff=[]
    for f in fs:
        d=max(map(sum,f))
        inf.append(fmt(((e,c) for e,c in f.items() if sum(e)==d),q))
        aff.append(fmt(f.items(),q))
    out=ring(w,q)+'ideal I='+','.join(inf)+';\nideal J=std(I);\n'
    out+='ideal A='+','.join(aff)+';\nideal B=std(A);\n'
    return out+f'print("{tag(w)} "+string(vdim(J))+" "+string(vdim(B)));kill R;'

def singular(source):
    proc=subprocess.run([os.environ.get('SINGULAR','Singular'),'-q'],
                        text=True,input='option(redSB);\n'+source+'\nquit;\n',
                        capture_output=True,check=True)
    if proc.stderr or '?' in proc.stdout or '//' in proc.stdout:
        raise RuntimeError((proc.stderr+proc.stdout)[:1200])
    return proc.stdout.strip().splitlines()

def batch(items,fn,workers,batchsize):
    def do(chunk):
        lines=singular('\n'.join(fn(w) for w in chunk))
        assert len(lines)==len(chunk)
        return lines
    groups=[items[i:i+batchsize] for i in range(0,len(items),batchsize)]
    with ThreadPoolExecutor(workers) as pool:
        return [s for group in pool.map(do,groups) for s in group]

def lift_two(w):
    x=[6,0,9,6,1]
    pts={s for f in equations(w) for s in breaks(f) if s>=Fraction(1,4)}
    assert pts=={Fraction(1,4),Fraction(1)}
    source='\n'.join(nil_test(w,s,range(2,max(w)+1))
                     for s in [Fraction(1,4),Fraction(5,8),Fraction(2)])
    source+='\n'+base(w,Fraction(1))
    source+='ideal T='+','.join(f'x{i}-{a}' for i,a in enumerate(x,2))+';\n'
    source+=f'print("{tag(w)} "+string(vdim(J))+" "+string(size(reduce(T,J))));kill R;'
    rows=singular(source)
    assert len(rows)==4 and all(r.split()[0]==tag(w) and r.split()[2]=='0' for r in rows)
    assert rows[-1].split()[1]=='1'
    M=integral_jacobian(w,x)
    assert det(M)%11==5
    return dict(method='integral lift',point=x,matrix=M,det=5,checks=rows)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--output',type=Path,default=Path('checked.json'))
    args=parser.parse_args()
    assert len(list(profiles()))==48
    W=list(enumerate_cases())
    assert len(W)==len(set(map(tag,W)))==2717
    assert all(w[10]!=0 and max(indices(w))<10 for w in W)
    assert Counter(max(w)-1 for w in W)==dict(enumerate((16,308,1027,977,341,46,2),1))
    print('Profiles',len(set(map(indices,W))),'cases',len(W),flush=True)
    keys=sorted(set(map(tail_key,W))-{()})
    rows=batch(keys,tail_job,args.workers,16)
    tails={}
    for k,row in zip(keys,rows):
        t,h=row.split()
        assert t==''.join(map(str,k))
        tails[t]=int(h)
    print('Second-scale homogeneous ideals',len(keys),flush=True)
    good=[w for w in W if tail_key(w)]
    assert len(good)==2661
    rows=batch(good,first_job,args.workers,20)
    done={}; primary={}
    for w,row in zip(good,rows):
        t,h,a=row.split(); assert t==tag(w) and a in ('0','1')
        k=''.join(map(str,tail_key(w)))
        primary[t]=[int(h),int(a),k]
        if int(h)==0:done[t]=dict(method='unit ideal')
        elif int(h)>0 and a=='0' and tails[k]>0:done[t]=dict(method='second scale')
    print('Initial exclusions',Counter(d['method'] for d in done.values()),flush=True)
    high={tag(w):w for w in W if max(w)>5 and tag(w) not in done}
    assert set(high)=={'211130456','211133456','211134567'}
    assert all(max(indices(w))==5 for w in high.values())  # common scale 1/(5-1)
    t='211134567'
    assert singular(augmented_job(high[t]))==[t+' 8 0']
    done[t]=dict(method='ramified lift',length=8)
    for t,w in high.items():
        if t not in done:done[t]=lift_two(w)
    low=sorted([w for w in W if tag(w) not in done],key=max,reverse=True)
    assert len(low)==157 and max(map(max,low))==5
    q=32003
    assert all(q%i for i in range(2,isqrt(q)+1))
    print('Three lifting exclusions passed. Checking',len(low),'projective systems.',flush=True)
    rows=batch(low,lambda w:q_job(w,q),args.workers,1)
    for w,row in zip(low,rows):
        t,inf,aff=row.split()
        assert t==tag(w) and int(inf)>0 and int(aff)==0,(w,row)
        done[t]=dict(method='projective',q=q,infinity_length=int(inf),affine_length=int(aff))
    assert set(done)==set(map(tag,W))
    counts=Counter(d['method'] for d in done.values())
    report=dict(counts=counts,primary=primary,tails=tails,cases=done)
    args.output.write_text(json.dumps(report,sort_keys=True,indent=1)+'\n')
    print('PASS',len(done),dict(counts),flush=True)

if __name__=='__main__':main()
