"""Parallel independent L-BFGS-B runs. Results depend on numerical eigensolvers."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json,sys
import search
def task(i):
    seed=912001+7919*i
    radii=[None,0,.1,.2,.3,.4,.5,.55,.6,.65,.7,.75,.8,.85,.9,.925,.95,.975,.99,.999,1.]
    a=radii[i%len(radii)]
    r=search.run(seed,a,100,3,135)
    return i,r
if __name__=='__main__':
    n=int(sys.argv[1]);procs=int(sys.argv[2])
    search.test()
    with ProcessPoolExecutor(max_workers=procs) as pool,Path('batch.jsonl').open('w') as f:
        for i,r in pool.map(task,range(n*21)):
            print(json.dumps(r,allow_nan=False),file=f,flush=True)
            print(i,r['a'],r['best']['distance'],r['function_evals'],flush=True)
