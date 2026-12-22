#!/usr/bin/env python3
"""Run the Lean kernel on independent prime blocks, then combine their exact intervals."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import argparse, os, subprocess, time
here=Path(__file__).resolve().parent

def compile_lean(name):
    start=time.monotonic()
    target=here/f'{name}.olean'
    temp=here/f'{name}.building.olean'
    path=here/'logs'/f'{name}.log'
    with path.open('w') as f:
        r=subprocess.run(['./lean-local','-o',temp.name,f'{name}.lean'],cwd=here,
                         stdout=f,stderr=subprocess.STDOUT)
    if r.returncode or not temp.is_file():
        raise RuntimeError(f'{name} failed: {path.read_text()[:1600]}')
    data=path.read_text()
    if 'sorryAx' in data or 'error:' in data or 'depends on axioms' not in data:
        raise RuntimeError(f'{name} produced unexpected output: {data[:1600]}')
    os.replace(temp, target)
    return time.monotonic()-start

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--resume',action='store_true',help='Keep previously checked blocks from this build only')
    args=p.parse_args()
    (here/'logs').mkdir(exist_ok=True)
    rows=[line.split() for line in (here/'batches.txt').read_text().splitlines()]
    start=time.monotonic()
    done=0
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        work={}
        for name,n,blocks in rows:
            out=here/f'{name}.olean'
            deps=[here/f'{name}.lean',here/'payload'/f'{name}.bin',here/'Ticket.olean',
                  here/'Numbers.olean',here/('Factorial.olean' if name.startswith('Large') else 'Numbers.olean')]
            if args.resume and out.is_file() and all(p.stat().st_mtime<=out.stat().st_mtime for p in deps):
                print('reused',name,flush=True)
                done+=int(n)
            else:
                work[pool.submit(compile_lean,name)]=(name,int(n))
        for f in as_completed(work):
            name,n=work[f]
            try:dt=f.result()
            except BaseException:
                for t in work:t.cancel()
                raise
            done+=n
            print('verified',name,n,'candidates',round(dt,2),'s; total',done,flush=True)
    assert done==sum(int(n) for _,n,_ in rows)
    compile_lean('Covered')
    print('PASS',len(rows),'groups',done,'candidates',round(time.monotonic()-start,2),'s',flush=True)

if __name__=='__main__':main()
