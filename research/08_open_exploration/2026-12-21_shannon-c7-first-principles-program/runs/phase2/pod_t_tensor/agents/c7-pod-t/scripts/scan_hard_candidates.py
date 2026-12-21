import sys,os,json,time
sys.dont_write_bytecode=True
import numpy as np
from scipy.optimize import least_squares
N=7; m=4
HERE=os.path.dirname(os.path.abspath(__file__))
CAMP=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','..'))
W4=os.path.join(CAMP,'runs/phase2/pod_t_tensor/agents/c7-t-w4/outputs')
d77=json.load(open(os.path.join(W4,'escape77_milp.json')))
dp3=json.load(open(os.path.join(W4,'escape_search_p3.json')))
Tlist=[]
for i,r in enumerate(d77['supports']):
    # hard if no coordinate and no block cert Q ok
    cc=r.get('coord_cert') or []
    bk=r.get('block_cert_Q_ok')
    if not cc and not bk:
        Tlist.append((f'S77_{i}_r{r["ranks_tuple"]}', r['O']))
for i,r in enumerate(dp3['rank_drop_records']):
    if 'coord_cert_allones' not in r and 'block_cert_Q_ok' not in r:
        Tlist.append((f'P3_{i}_r{r["ranks_tuple"]}', r['O']))
print('hard candidates',len(Tlist),flush=True)
def residual(p,T):
    A=p[:28].reshape(4,N); B=p[28:56].reshape(4,N); C=p[56:84].reshape(4,N)
    R=np.einsum('ia,jb,kc,abc->ijk',A,B,C,T)
    for i in range(4): R[i,i,i]-=1.0
    return R.ravel()
rng=np.random.default_rng(123)
out=[]
for name,O in Tlist:
    T=np.zeros((N,N,N))
    for v in range(N): T[v,v,v]=1.0
    for t in O: T[tuple(t)]=1.0
    best=1e9
    for s in range(3):
        p0=rng.normal(size=84)
        sol=least_squares(residual,p0,args=(T,),method='trf',max_nfev=1200,xtol=1e-14,ftol=1e-14,gtol=1e-14)
        best=min(best,float(np.max(np.abs(sol.fun))))
        if best<1e-11: break
    out.append({'name':name,'size':len(O),'best_residual_3starts':best})
    print(name,'size',len(O),'res',best,flush=True)
json.dump(out,open(os.path.join(HERE,'..','outputs','hard_candidates_ls.json'),'w'),indent=1)
