"""Exhaust nonisomorphic graphs by order. Native inner loop, Python exact aggregation."""
import argparse,subprocess,json,concurrent.futures,os
from fractions import Fraction
from pathlib import Path
from itertools import combinations
NUM=[1,1,2,4,11,34,156,1044,12346,274668,12005168]
def masks(gs, n):
    f={0}
    for g in gs:
        f|={s|g for s in f}
    return sorted(f),[sum(1 for s in f if s>>i&1) for i in range(n)]

def decode(s):
    n=ord(s[0])-63;N=[1<<i for i in range(n)]
    bits=''.join(f'{ord(c)-63:06b}' for c in s[1:])
    for j in range(1,n):
        for i in range(j):
            if bits[j*(j-1)//2+i]=='1':
                N[i]|=1<<j;N[j]|=1<<i
    return N

def independent_gens(N):
    return [s for s in range(1<<len(N)) if all((s&N[i])==1<<i for i in range(len(N)) if s>>i&1)]

def partition(spec):
    geng,n,i,z=spec
    with subprocess.Popen([geng,'-q',str(n),f'{i}/{z}'],stdout=subprocess.PIPE) as p:
        raw=subprocess.check_output(['./enumerate'],stdin=p.stdout,text=True)
        assert p.wait()==0
    return [line.split() for line in raw.splitlines()]

def run(ex,geng,n,workers):
    parts=1 if n<=8 else workers if n==9 else workers*3
    acc={};ext={}
    for rows in ex.map(partition,[(geng,n,i,parts) for i in range(parts)]):
        for k,*v in rows:
            if '.' not in k:
                acc[k]=[a+int(b) for a,b in zip(acc.get(k,[0]*len(v)),v)]
            else:
                a,b,num,g,vec=v
                q=Fraction(int(a),int(b))
                if k not in ext or q<ext[k][0]:ext[k]=[q,0,g,vec]
                if q==ext[k][0]:ext[k][1]+=int(num)
    fields='graphs counterexamples graph_any_below_half all_equal_half max_equal_half graph_any_equal_half vertices_equal_half vertices_below_half'.split()
    out={t:dict(zip(fields,acc[t])) for t in ['closed','maximal']}
    assert acc['closed'][0]==acc['maximal'][0]==NUM[n]
    out['checks']=dict(zip(['clusters','vertex_tests','half_iff_clique_component_failures','half_iff_simplicial_failures','max_half_iff_cluster_failures'],acc['checks']))
    assert acc['checks'][1]==n*NUM[n] and acc['checks'][3:]==[0,0]
    for k,(q,count,g,vec) in ext.items():
        tag,stat=k.split('.')
        N=decode(g); assert len(N)==n
        I=independent_gens(N)
        gen=N if tag=='closed' else [s for s in I if all(t==s or (t&s)!=s for t in I)]
        fam,freq=masks(gen,n)
        assert freq==[int(x) for x in vec.split(',')]
        assert q==Fraction((min if stat=='least' else max)(freq),len(fam)-(stat=='most_noempty'))
        out[tag][stat]=dict(fraction=str(q),graphs=count,g6=g,N=N,family_size=len(fam),frequencies=freq)
        F,fr=masks(I,n)
        assert F==list(range(1<<n)) and fr==[1<<(n-1)]*n
    out['all_independent']=dict(family_size=1<<n,frequency=1<<(n-1))
    print(n,acc,[(k,str(v[0])) for k,v in ext.items()],flush=True)
    return out

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--geng',default='geng');ap.add_argument('--workers',type=int,default=6)
    ap.add_argument('--lo',type=int,default=1);ap.add_argument('--hi',type=int,default=10)
    ap.add_argument('--output',default='counts.json');args=ap.parse_args()
    subprocess.run(['c++','-std=c++20','-O3','enumerate.cpp','-o','enumerate'],check=True)
    out={}
    with concurrent.futures.ThreadPoolExecutor(args.workers) as ex:
        for n in range(args.lo,args.hi+1):
            out[str(n)]=run(ex,args.geng,n,args.workers)
            Path(args.output).write_text(json.dumps(out,indent=2)+'\n')
