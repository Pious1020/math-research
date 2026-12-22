"""Run the projective modular exclusions, with one self-contained script per case."""
import concurrent.futures as cf
from pathlib import Path
import os, time, subprocess,sys
from projective import field_code
from scenarios import count,parse
def planned():
    return sorted({t for t,s,k,h,a in map(str.split,open('slopes.log')) if int(a) and t not in ('211134567','023451016')},key=lambda t:(-max(map(int,t)),t))
def run(t):
    target=Path('q_runs')/(t+'.log')
    q=int(os.getenv('QPRIME','32003'))
    algorithm=os.getenv('ALGO5','slimgb') if count(parse(t))>=5 else os.getenv('ALGO','std')
    src='option(redSB);\n'+field_code(parse(t),q,algorithm)+'quit;\n'
    t0=time.monotonic()
    try:
        out=subprocess.run([os.environ.get('SINGULAR','Singular'),'-q'],input=src,text=True,capture_output=True,timeout=3600,check=True).stdout
        lines=out.strip().splitlines()
        target.write_text(out)
        ok=len(lines)==2 and lines[0].startswith(t+' INF ') and int(lines[0].split()[2])>0 and lines[1]==t+' AFF 0 1'
        return [t,algorithm,q,round(time.monotonic()-t0,3),'pass' if ok else 'fail']
    except Exception as e:
        return [t,algorithm,q,round(time.monotonic()-t0,3),str(e)[:80]]
if __name__=='__main__':
    jobs=sys.argv[1:] or planned()
    Path('q_runs').mkdir(exist_ok=True)
    print('Queued',len(jobs),flush=True)
    with cf.ThreadPoolExecutor(max_workers=int(os.getenv('NCPU','1'))) as pool:
        for f in cf.as_completed([pool.submit(run,t) for t in jobs]):
            print(*f.result(),flush=True)
