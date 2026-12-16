import numpy as np, time
import w3_search as ws, w3_mixed as wm, w3_run_cell as rc
d,k=6,3
best=rc.load_cell(d,k); bv=1/wm.energy(best,d,k); print('start',bv)
rng=np.random.default_rng(0); t0=time.time()
for t in range(12):
    sig=0.01*2**t if t<8 else 0.2
    q=best*np.exp(rng.normal(scale=sig,size=len(best))); q/=q.sum()
    p,E,kkt=ws.local_solve(q,d,k)
    v=1/E
    print('t',t,'sig %.3g'%sig,'v %.6f'%v,flush=True)
    if v>bv+1e-9: bv=v; best=p; rc.save_cell(d,k,bv,best); print('   improved')
print('final',bv,'time',round(time.time()-t0,1))
