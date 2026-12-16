import numpy as np, time
import w3_search as ws, w3_mixed as wm, w3_run_cell as rc
d,k=6,5
best=rc.load_cell(d,k); bv=1/wm.energy(best,d,k); print('start (6,5)',bv)
rng=np.random.default_rng(0); t0=time.time()
# 1) perturbations of best
for t in range(8):
    sig=[0.02,0.05,0.1,0.2,0.4,0.8,0.05,0.2][t]
    q=best*np.exp(rng.normal(scale=sig,size=len(best))); q/=q.sum()
    p,E,kkt=ws.local_solve(q,d,k); v=1/E
    print('pert',t,'sig',sig,'v %.4f'%v,flush=True)
    if v>bv+1e-9: bv=v; best=p; rc.save_cell(d,k,bv,best); print('  improved')
# 2) random sparse
for t in range(10):
    m=int(rng.choice([30,60,120,250,500,1000,2000]))
    q=ws.sparse_init(d,m,rng)
    p,E,kkt=ws.local_solve(q,d,k); v=1/E
    print('sparse',t,'m',m,'v %.4f'%v,flush=True)
    if v>bv+1e-9: bv=v; best=p; rc.save_cell(d,k,bv,best); print('  improved')
# 3) tensor (5,4)+(1,1)
if rc.load_cell(5,4) is not None and rc.load_cell(1,1) is not None:
    q=rc.tensor_init(6,5,5,4,1,1); print('tensor init',1/wm.energy(q,6,5))
    p,E,kkt=ws.local_solve(q,6,5); print('tensor ->',1/E,flush=True)
    if 1/E>bv: bv=1/E; best=p; rc.save_cell(d,k,bv,best)
print('FINAL (6,5)',bv,'time',round(time.time()-t0,1))
