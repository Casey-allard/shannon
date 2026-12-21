import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from f7quot import *
from mis_search import greedy_maxdeg, lns_search
rng = np.random.default_rng(999)
outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'outputs')
res=[]
for trial in range(10):
    while True:
        A=rng.integers(0,7,size=(4,5),dtype=np.int64)
        if is_cube_free_systematic(A): break
    qg=QuotientGraph(A)
    t0=time.time()
    T = greedy_maxdeg(qg, rng)
    g=len(T)
    T2,it = lns_search(qg, rng, T_init=T, seconds=4.0, max_drop=4)
    res.append((len(qg.S),g,len(T2)))
    print("trial",trial,"|S|",len(qg.S),"greedy",g,"lns",len(T2),"iters",it,"elapsed",round(time.time()-t0,1),flush=True)
    if len(T2)>=15:
        np.save(os.path.join(outdir,f'T_random_{trial}_{len(T2)}.npy'),np.array(T2,dtype=np.int64))
        np.save(os.path.join(outdir,f'A_random_{trial}.npy'),A)
print(res)
