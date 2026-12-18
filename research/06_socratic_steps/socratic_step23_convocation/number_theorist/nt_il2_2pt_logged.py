import itertools, json, time, sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog

n=3; N=343
allt=list(itertools.product(range(7),repeat=n))
inB=lambda t: all(x in (0,1,6) for x in t)
D=[t for t in allt if not inB(t)]
reps=[]; seen=set()
for t in D:
    if t in seen: continue
    neg=tuple((-x)%7 for x in t); reps.append(t); seen.add(t); seen.add(neg)
nv=len(reps)
A=np.zeros((N,nv))
for r,xi in enumerate(allt):
    for j,t in enumerate(reps):
        v=sum(xi[i]*t[i] for i in range(n))%7
        A[r,j]=2*np.cos(2*np.pi*v/7)
print('nv',nv,'start',time.time(),flush=True)
for C in [34,33]:
    t0=time.time()
    cons=[LinearConstraint(A, -float(C), np.inf),
          LinearConstraint(np.ones((1,nv)), (C*C-C)/2, (C*C-C)/2)]
    res=milp(np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(np.zeros(nv), np.full(nv,float(C))),
             constraints=cons, options={'time_limit':600,'disp':True,'mip_rel_gap':0.0})
    print('MILP C=',C,'status',res.status,'success',res.success,'message',str(res.message)[:200],'time',time.time()-t0, flush=True)
    if res.x is not None:
        x=np.round(res.x).astype(int)
        print('  round sum',x.sum(),'max',x.max(),'nonzero',(x>0).sum())
        print('  frac max',np.abs(res.x-np.round(res.x)).max())
        np.save(f'il2_2pt_{C}_x.npy', res.x)
        json.dump({'C':C,'status':int(res.status),'success':bool(res.success),'x':res.x.tolist()}, open(f'il2_2pt_{C}_result.json','w'))
        # exact verify
        if res.success:
            print('  min hat', (C + A@x).min(), 'sum', x.sum(), 'max', x.max())
            json.dump({'C':C,'N_reps':x.tolist(),'reps':reps}, open(f'il2_2pt_{C}_witness.json','w'))