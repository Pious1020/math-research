"""Repackage the trial-division cover for kernel checking. This writer is untrusted.

Each Lean ticket proves a conclusion for the printed endpoints. The kernel checks
the supplied integers, including primality, regardless of the origin of this data.
"""
import argparse
from array import array
from pathlib import Path
from math import isqrt
import gzip
import struct
import sys

from factorial import tree

here=Path(__file__).resolve().parent
target=2220000000000  # exclusive H, inclusive n
big_start=2097152
small_bound=2048
large_cap=2113536
short_intervals=[(1,2,2),(2,7,4),(7,32,8),(32,61,16),(63,128,16),(128,677,64),(680,2048,64)]
def ok(p,H):
    return H<p<=2*H+1 and max(2*H-p,0)**2<=p-H and H*H<2*(p-H)**2

def small_primes(L,U,cap):
    ps=array('Q')
    while L<U:
        p=2*L+1
        while p>L and not all(p%k for k in range(2,isqrt(p)+1)):
            p-=2
        assert cap<p<=cap*cap and ok(p,L),(L,p)
        ps.append(p)
        while L<U and ok(p,L): L+=1
    return ps

def read_old():
    mid,large=array('Q'),array('Q')
    payload=gzip.decompress((here.parent/'prime-cover.bin.gz').read_bytes())
    header,raw=payload.split(b'\n',1)
    a,b,parts=map(int,header.split())
    assert (a,b,parts)==(16,target-1,512)
    records=struct.iter_unpack('<H',raw)
    for i in range(parts):
        L=a+(b-a+1)*i//parts
        end=a+(b-a+1)*(i+1)//parts
        while L<end:
            g=next(records)[0]
            if not g:
                assert L<small_bound
                L+=1
                continue
            p=2*L-g
            R=min((p+isqrt(L)-1)//2+1,end)
            if R>small_bound and L<big_start:mid.append(p)
            if R>big_start:large.append(p)
            L=R
    assert next(records,None) is None
    return mid,large

def split_blocks(ps,lo,hi,maxdepth):
    i=0
    while i<len(ps):
        n=min(maxdepth,(len(ps)-i).bit_length()-1)
        z=i+(1<<n)
        l=lo if i==0 else ps[i]//2
        r=hi if z==len(ps) else ps[z]//2
        assert ps[i]//2<=l
        yield i,n,l,r
        i=z

def emit_group(name,cap,lo,hi,ps,maxdepth,share,section=None):
    # Optionally store a section of the prime sequence in an independent file.
    assert cap<min(ps) and max(ps)<=cap*cap and max(ps)<2**43
    datafile=f'payload/{name}.bin'
    path=here/datafile
    path.parent.mkdir(exist_ok=True)
    path.write_bytes(ps.tobytes() if sys.byteorder=='little' else b''.join(struct.pack('<Q',p) for p in ps))
    lines=['import '+('Factorial' if share else 'Numbers'),
           'namespace PrimeWindows',f'namespace {name}','set_option maxHeartbeats 0',
           'set_option maxRecDepth 2000']
    if not share:
        assert cap==1<<(cap.bit_length()-1)
        lines += [f'def common : Nat := fac {cap.bit_length()-1} 0',
                  'theorem common_gt : 1 < common := by decide +kernel',
                  f'theorem common_dvd : divs 0 {cap} common := fac_spec {cap.bit_length()-1} 0']
    thms=[]
    for j,(i,n,l,r) in enumerate(split_blocks(ps,lo,hi,maxdepth)):
        t=f'check{j}'
        lines += [f'def data{j} : Nat := proposeBlock "{datafile}" at {i} depth {n}',
                  f'theorem {t} : Range {l} {r} :=',
                  f'  ticket {cap} {n} data{j} {l} {r} common common_dvd common_gt',
                  '    (by decide +kernel) (by decide +kernel)']
        thms.append(t)
    lines += [f'theorem covers : Range {lo} {hi} := '+tree(thms,lambda a,b:f'(merge {a} {b})'),
              f'end {name}','end PrimeWindows',f'#print axioms PrimeWindows.{name}.covers']
    (here/f'{name}.lean').write_text('\n'.join(lines)+'\n')
    return name,len(ps),len(thms)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--depth',type=int,default=13)
    parser.add_argument('--per-file',type=int,default=16)
    par=parser.parse_args()
    groups=[]
    for i,(a,b,cap) in enumerate(short_intervals):
        groups.append(emit_group(f'Short{i}',cap,a,b,small_primes(a,b,cap),par.depth,False))
    mid,big=read_old()
    groups.append(emit_group('Middle',2048,small_bound,big_start,mid,par.depth,False))
    jump=(1<<par.depth)*par.per_file
    bulk=[]
    for i in range(0,len(big),jump):
        j=min(i+jump,len(big))
        label=f'Large{i//jump:03d}'
        l=big_start if i==0 else big[i]//2
        r=target if j==len(big) else big[j]//2
        groups.append(emit_group(label,large_cap,l,r,big[i:j],par.depth,True))
        bulk.append(label+'.covers')
    lines=['import '+g[0] for g in groups]+['namespace PrimeWindows',
      'theorem low : Range 1 61 := merge (merge Short0.covers Short1.covers) (merge Short2.covers Short3.covers)',
      'theorem middle : Range 63 677 := merge Short4.covers Short5.covers',
      'theorem tall : Range 680 2220000000000 := merge (merge Short6.covers Middle.covers)',
      '  '+tree(bulk, lambda x,y:f'(merge {x} {y})'), 'end PrimeWindows',
      '#print axioms PrimeWindows.low','#print axioms PrimeWindows.middle','#print axioms PrimeWindows.tall']
    (here/'Covered.lean').write_text('\n'.join(lines)+'\n')
    (here/'batches.txt').write_text(''.join(f'{name} {n} {blocks}\n' for name,n,blocks in groups))
    print(len(groups),'groups',sum(g[1] for g in groups),'candidate primes',sum(g[2] for g in groups),'kernel blocks')
    print('small',groups[:7],'middle',len(mid),'large',len(big))

if __name__=='__main__':main()
