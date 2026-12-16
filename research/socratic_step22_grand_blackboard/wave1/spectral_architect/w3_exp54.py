import numpy as np, time
import w3_search as ws, w3_mixed as wm, w3_run_cell as rc
d,k=5,4
best=rc.load_cell(d,k); print('start',1/wm.energy(best,d,k))
rng=np.random.default_rng(0)
# 1) perturbed basin hopping
for t in range(40):
    # multiplicative noise on all coords (small sigma)
    sig=0.05 if t<20 else 0.15
    q=best*np.exp(rng.normal(scale=sig,size=len(best))); q/=q.sum()
    p,E,kkt=ws.local_solve(q,d,k)
    v=1/E
    if v>1/wm.energy(best,d,k)+1e-8:
        best=p; print('improved pert',t,v,flush=True)
print('after perturb',1/wm.energy(best,d,k))

# 2) beta continuation: solve at beta then use as init at beta=1
for b in [1.1,1.2,1.5,1.8,2.0]:
    p0=ws.blurred_init(np.array(ws.load_words()[d]),d,k,0,blur=0.04)
    q,E,kkt=ws.local_solve(p0,d,k,beta=b)
    p2,E2,k2=ws.local_solve(q,d,k,beta=1.0)
    v2=1/E2
    print('beta',b,'value at b',1/E,'-> at 1',v2,flush=True)
    if v2>1/wm.energy(best,d,k): best=p2
print('best now',1/wm.energy(best,d,k))
