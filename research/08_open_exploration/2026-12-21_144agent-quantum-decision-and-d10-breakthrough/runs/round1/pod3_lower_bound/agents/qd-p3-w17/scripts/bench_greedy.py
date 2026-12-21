#!/usr/bin/env python3
import sys, time, json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; sys.path.insert(0,str(HERE))
import wd_common as wc, torus_greedy as tg
OUT=HERE.parent/"outputs"
res={}
rng=np.random.default_rng(7)
for d,delta in [(6,np.array([0,0,2,6,0,6])),(7,np.array([2,0,0,6,1,0,0]))]:
    for name,dl in [("box",None),("H_delta",delta)]:
        t0=time.time(); g=tg.TorusGraph(d,dl); sizes=[]
        for tr in range(4 if d==7 else 8):
            sel=g.greedy(rng); sizes.append(len(sel))
            assert tg.check_independent_torus(g,sel)
        res[f"d{d}_{name}"]={"sizes":sizes,"max":max(sizes),"mean":float(np.mean(sizes)),"s":round(time.time()-t0,1)}
        print(f"d={d} {name}: sizes={sizes} max={max(sizes)} time={time.time()-t0:.1f}s",flush=True)
(OUT/"bench_greedy.json").write_text(json.dumps(res,indent=1))
