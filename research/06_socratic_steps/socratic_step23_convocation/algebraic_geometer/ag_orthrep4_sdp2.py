import numpy as np, itertools, warnings
warnings.filterwarnings('ignore')
import cvxpy as cp

U=np.load('orthrep4_U.npy'); n,d=U.shape
nonadj=[(i,j) for i in range(n) for j in range(i+1,n) if (j-i)%n not in (1,n-1)]
best_t=0; bsign=None; bS=None
for sg in itertools.product([1,-1], repeat=n):
    S=cp.Variable((d,d), symmetric=True); P=cp.Variable((d,d), symmetric=True); N=cp.Variable((d,d), symmetric=True); t=cp.Variable()
    cons=[P>>0,N>>0,S==P-N, cp.trace(P)+cp.trace(N)<=1]
    for i,j in nonadj: cons.append(U[i]@S@U[j]==0)
    for i in range(n): cons.append(sg[i]*(U[i]@S@U[i])>=t)
    p=cp.Problem(cp.Maximize(t),cons)
    try: p.solve(solver='CLARABEL')
    except Exception: continue
    if p.status in ('optimal','optimal_inaccurate') and p.value is not None and p.value>best_t:
        best_t=p.value; bsign=sg; bS=S.value
print('best t', best_t, 'bound 1/t', 1/best_t if best_t>0 else None, 'sign', bsign)
if bS is not None:
    ev=np.linalg.eigvalsh(bS); print('S eig', ev); print('diag', np.round(np.diag(bS),6)); np.save('orthrep4_bestS.npy', bS)
json_out=dict(t=float(best_t), bound=float(1/best_t) if best_t>0 else None)
import json; json.dump(json_out, open('orthrep4_bound.json','w'), indent=1)
