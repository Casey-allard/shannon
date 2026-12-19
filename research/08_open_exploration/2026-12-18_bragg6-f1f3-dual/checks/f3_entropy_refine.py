#!/usr/bin/env python3
"""Refine the F3 entropy minimizer found by f3_entropy_search.py."""
import json, math, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, minimize
import f3_entropy_search as fs

HERE=Path(__file__).resolve().parent
OUT=HERE/'f3_entropy_refine_results.json'
SRC=HERE/'f3_entropy_search_results.json'


def main():
    A,b,xs,reps=fs.setup3(); rng=np.random.default_rng(20261221)
    j=json.loads(SRC.read_text()); p=np.zeros(343)
    for s,v in zip(j['best_p'],j['best_values']): p[s[0]*49+s[1]*7+s[2]]=v
    best=fs.entropy(p); bestp=p.copy(); src='initial'
    print('initial',best,best/3-math.log(fs.THETA),flush=True)
    # deterministic powers
    for k in [5,8,12,16,24,32]:
        q=p.copy()
        for _ in range(50):
            qv=fs.vertex(A,b,np.maximum(q,1e-12)**(k-1))
            if qv is None or np.max(np.abs(qv-q))<1e-12: break
            q=qv
        h=fs.entropy(q)
        print('power',k,h,h/3-math.log(fs.THETA),flush=True)
        if h<best: best,bestp,src=h,q.copy(),f'power{k}'
    # random tilt around current best
    for t in range(1500):
        alpha=10.0**rng.uniform(-4,0)   # scales from tiny to strong perturb
        # random objective around gradient of p^4 plus noise
        c=bestp**3 + alpha*rng.normal(size=343)/np.sqrt(343)
        q=fs.vertex(A,b,c)
        if q is None: continue
        h=fs.entropy(q)
        if h<best:
            best,bestp,src=h,q.copy(),f'tilt{t}_a{alpha:.2g}'
            print('new',best,best/3-math.log(fs.THETA),src,flush=True)
    print('after tilt',best,flush=True)
    # polish
    q,rr=fs.polish_slsqp(bestp,A,b)
    h=fs.entropy(q)
    print('slsqp',h,h/3-math.log(fs.THETA),rr.success if rr is not None else None,flush=True)
    if h<best: best,bestp,src=h,q.copy(),'slsqp'
    rec={'best_H':best,'best_delta':best/3-math.log(fs.THETA),'best_source':src,
         'best_support':int(np.sum(bestp>1e-12)),
         'best_p':[[int(i//49),int((i//7)%7),int(i%7)] for i in np.where(bestp>1e-12)[0]],
         'best_values':[float(v) for v in bestp[bestp>1e-12]],
         'residual':float(np.max(np.abs(A@bestp-b))),'norm2':float(bestp@bestp)}
    OUT.write_text(json.dumps(rec,indent=1)+'\n')
    print('FINAL',best,rec['best_delta'],src,flush=True)

if __name__=='__main__': main()
