#!/usr/bin/env python3
"""Falsification by multistart basin hopping with a smoothed minimum and L-BFGS-B."""
import os
for k in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import argparse,json,math,time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

def unpack(x):
    unit=np.exp(1j*x[9:17])
    return np.r_[x[0]+0j,x[1:9]*unit],unit

def spectrum(z):
    # roots of P', in the original coordinates
    return np.roots(np.poly(z)[:-1]*np.arange(9,0,-1))

def score(x):
    z,_=unpack(x)
    w=spectrum(z)
    return float(np.min(np.abs(w-z[0]))),w

def obj(x,tau):
    z,u=unpack(x)
    w=spectrum(z)
    diff=w-z[0]
    dd=np.abs(diff)**2
    m=dd.min()
    a=np.exp((m-dd)/tau)
    value=m-tau*np.log(a.sum())
    # At a simple critical point, dw/dz_j = (w-z_j)^(-2) / sum (w-z_l)^(-2).
    with np.errstate(all='ignore'):
        inv=1/(w[:,None]-z[None,:])**2
        dz=inv/inv.sum(axis=1)[:,None]
        dz[:,0]-=1
        g=(2*(a/a.sum())*np.conj(diff))@dz
        g=np.r_[g[0].real,(g[1:]*u).real,(g[1:]*1j*z[1:]).real]
    if not np.all(np.isfinite(g)):g=np.zeros(17)
    return -float(value),-g

def initial(rng,n,a):
    b=rng.uniform(0.,1.) if a is None else a
    angles=np.arange(1,9)*(2*np.pi/9)
    if n%5==0:
        return np.r_[b,np.ones(8),angles+rng.normal(size=8)*10.**rng.uniform(-5.,-0.1)]
    if n%5==1:
        return np.r_[b,np.ones(8),rng.uniform(-np.pi,np.pi,8)]
    if n%5==2:
        return np.r_[b,np.sqrt(rng.random(8)),rng.uniform(-np.pi,np.pi,8)]
    if n%5==3:
        return np.r_[b,np.ones(8),np.arange(8)*(np.pi/4)+rng.normal(size=8)*.12+rng.uniform(0,np.pi/4)]
    return np.r_[b,1-rng.random(8)**4,rng.normal(np.pi,.88,8)]

def run(seed,a,starts,hops,maxiter):
    rng=np.random.default_rng(seed)
    bounds=[(0.,1.) if a is None else (a,a)]+[(0.,1.)]*8+[(None,None)]*8
    fevals=0; best=-1.; winner=None;endpoint=[]
    for i in range(starts):
        x=initial(rng,i,a)
        top=-1.
        for j in range(hops+1):
            if j:
                x=good.copy()
                h=10.**rng.uniform(-3.5,-.2)
                x[1:9]=np.clip(x[1:9]+h*rng.normal(size=8),0,1)
                x[9:]+=h*rng.normal(size=8)
                if a is None:x[0]=np.clip(x[0]+rng.normal()*h,0,1)
            for tau in (0.055,0.006,0.00045,0.000016):
                y=minimize(obj,x,args=(tau,),method='L-BFGS-B',jac=True,bounds=bounds,
                           options=dict(maxiter=maxiter,gtol=2e-10,ftol=3e-15,maxls=30))
                fevals+=int(y.nfev)
                x=y.x
                d,w=score(x)
                if d>top:top=d;good=x.copy()
                if d>best:
                    best=d
                    winner=dict(distance=d,x=x.tolist(),critical=[[float(v.real),float(v.imag)] for v in w],
                                start=i,hop=j,tau=tau)
            if top>1+1e-7:break
        endpoint.append(top)
    return dict(seed=seed,a=a,starts=starts,hops=hops,maxiter=maxiter,function_evals=fevals,
                best=winner,by_start=endpoint)

def test():
    rng=np.random.default_rng(3001)
    err=0
    for i in [1,2,4,6,7,9]:
        x=initial(rng,i,None)
        h=rng.normal(size=x.shape)
        y,g=obj(x,.03)
        dif=(obj(x+1.e-6*h,.03)[0]-obj(x-1.e-6*h,.03)[0])/2.e-6
        err=max(err,abs(float(g@h)-dif))
    print('directional derivative error',err,flush=True)
    assert err<3e-4

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--seed',type=int,default=20261219)
    p.add_argument('--starts',type=int,default=12)
    p.add_argument('--hops',type=int,default=1)
    p.add_argument('--maxiter',type=int,default=90)
    p.add_argument('--radii',default='free,0,0.2,0.4,0.6,0.7,0.8,0.85,0.9,0.95,0.99,0.999,1')
    p.add_argument('--out',type=Path,default=Path('search.jsonl'))
    args=p.parse_args()
    test();start=time.monotonic()
    with args.out.open('w') as out:
        for i,rad in enumerate(args.radii.split(',')):
            a=None if rad=='free' else float(rad)
            j=run(args.seed+1009*i,a,args.starts,args.hops,args.maxiter)
            print(json.dumps(j,allow_nan=False),file=out,flush=True)
            print(rad,'best',format(j['best']['distance'],'.15g'),'a',j['best']['x'][0],
                  'evals',j['function_evals'],'time',round(time.monotonic()-start,2),flush=True)
