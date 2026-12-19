#!/usr/bin/env python3
"""Second F3 entropy search: larger random-vertex sample plus power-4 ascent."""
import json, math, time
from pathlib import Path
import numpy as np
import f3_entropy_search as fs

HERE=Path(__file__).resolve().parent
OUT=HERE/'f3_entropy_sample2_results.json'

def main():
    A,b,xs,reps=fs.setup3(); rng=np.random.default_rng(20261222); t0=time.time()
    bestH=999.; bestp=None; cand=[]
    for t in range(5000):
        p=fs.vertex(A,b,rng.normal(size=343))
        if p is None: continue
        h=fs.entropy(p); cand.append((h,p))
        if h<bestH: bestH,bestp=h,p.copy()
    print('random 5000 best',bestH,time.time()-t0,flush=True)
    cand.sort(key=lambda x:x[0])
    # power4 ascent from top 120 seeds
    for j,(h,s) in enumerate(cand[:120]):
        p=s.copy()
        for it in range(30):
            q=fs.vertex(A,b,np.maximum(p,1e-12)**3)
            if q is None or np.max(np.abs(q-p))<1e-12: break
            p=q
        hh=fs.entropy(p)
        if hh<bestH: bestH,bestp=hh,p.copy(); print('new',j,bestH,flush=True)
    print('after power4',bestH,time.time()-t0,flush=True)
    if bestp is not None:
        q,rr=fs.polish_slsqp(bestp,A,b); h=fs.entropy(q)
        print('slsqp',h,flush=True)
        if h<bestH: bestH,bestp=h,q.copy()
    rec={'best_H':bestH,'best_delta':bestH/3-math.log(fs.THETA),
         'best_support':int(np.sum(bestp>1e-12)),
         'best_p':[[int(i//49),int((i//7)%7),int(i%7)] for i in np.where(bestp>1e-12)[0]],
         'best_values':[float(v) for v in bestp[bestp>1e-12]],
         'residual':float(np.max(np.abs(A@bestp-b))),'norm2':float(bestp@bestp)}
    OUT.write_text(json.dumps(rec,indent=1)+'\n'); print('FINAL',bestH,rec['best_delta'],flush=True)

if __name__=='__main__': main()
