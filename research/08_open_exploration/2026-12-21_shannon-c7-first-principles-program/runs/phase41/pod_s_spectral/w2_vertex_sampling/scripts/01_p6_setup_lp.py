#!/usr/bin/env python3
r"""Phase41: independent P6 LP matrix setup [first5 rows W1 tensor6], known crystal feasibility,
bounded HiGHS random-objective attempt; record status/timing only if no vertex."""
import json,math,sys,time,itertools
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix,kron
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); N=7**6; M=5**6
W1=np.eye(7)
for i in range(7): W1[i,(i+1)%7]=u; W1[i,(i-1)%7]=u
Wsel=W1[:5,:]; rW=int(np.linalg.matrix_rank(Wsel)); t0=time.time()
A=csr_matrix(Wsel)
for _ in range(5): A=kron(A,csr_matrix(Wsel),format='csr')
b=(theta**(-6))*np.ones(M)
print('Wsel rank',rW,'A',A.shape,'nnz',A.nnz,'build sec',round(time.time()-t0,2),flush=True)
out={'P6':'W^{tensor6}p=theta^-6 1; reduced A=Wsel^{tensor6}, Wsel=first5 rows of W1 (rank5), b=theta^-6 ones','theta':theta,'A_shape':list(A.shape),'A_nnz':int(A.nnz),'Wsel_rank':rW,'build_seconds':round(time.time()-t0,2)}
def kperp_p(K,n=6):
    Kmod=np.array(K,dtype=np.int64)%7; allv=np.array(list(itertools.product(range(7),repeat=n)),dtype=np.int64); mask=np.all((allv@Kmod.T)%7==0,axis=1); idx=np.where(mask)[0]; p=np.zeros(7**n); p[idx]=1/len(idx); return p,idx
out['known']={}
for nm,K in [('Kstar',[[0,2,3,1,1,0],[1,5,3,2,0,2]]),('orbit5_R2min',[[0,1,0,1,2,3],[1,2,2,0,5,3]]),('leadK',[[1,1,2,4,6,4],[5,3,2,1,5,6]])]:
    p,idx=kperp_p(K,6); res=float(np.max(np.abs(A@p-b))); out['known'][nm]={'support':int(len(idx)),'sum':float(p.sum()),'A_resid_max':res}; print(nm,out['known'][nm],flush=True)
# bounded single random objective LP attempt
rng=np.random.default_rng(20261241); c=rng.standard_normal(N); ts=time.time()
try:
    res=linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method='highs',options={'presolve':True,'time_limit':25})
    st={'status':int(res.status),'success':bool(res.success),'message':str(res.message)[:200],'nit':getattr(res,'nit',None),'seconds':round(time.time()-ts,2)}
    if res.success and res.x is not None:
        p=np.maximum(res.x,0); supp=p>1e-10; st.update({'fun':float(res.fun),'support':int(supp.sum()),'sum':float(p.sum()),'minp':float(p.min()),'maxp':float(p.max()),'A_resid':float(np.max(np.abs(A@p-b)))})
        np.save(OUT/'lp_vertex_random_seed20261241.npy',p)
    out['lp_attempt']=st
except Exception as e:
    out['lp_attempt']={'error':repr(e),'seconds':round(time.time()-ts,2)}
print('LP',out['lp_attempt'],flush=True)
out['note']='If LP not success within time_limit, no vertex was evaluated; no R2/Rphi claims at LP vertices beyond known baselines.'
json.dump(out,open(OUT/'01_p6_setup_lp.json','w'),indent=2); print('DONE',flush=True)
