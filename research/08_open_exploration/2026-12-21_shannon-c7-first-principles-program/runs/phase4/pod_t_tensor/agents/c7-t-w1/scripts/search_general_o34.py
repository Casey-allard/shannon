#!/usr/bin/env python3
"""Phase 4 w1: search GENERAL non-symmetric real maps A,B,C (84 vars, no A=B
restriction) for O34_allones F567 (also all three O34 families for comparison).
Numerical diagnostics only; reports max maps-only Jacobian ranks per seed.
Writes raw numeric candidates to ../outputs/numeric_general_o34.json
"""
import sys, os, json, itertools, time
sys.dont_write_bytecode=True
import numpy as np
from scipy.optimize import least_squares
HERE=os.path.dirname(os.path.abspath(__file__))
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','..'))
INV=os.path.join(ROOT,'runs','phase1','pod_t_tensor','agents','c7-t-w2','outputs','phase1_invariants.json')
with open(INV) as f: inv=json.load(f)
N=7
def build_T(fam):
    T=np.zeros((7,7,7))
    for v in range(7): T[v,v,v]=1.0
    for (u,a,b) in inv[fam]['O34']:
        T[u,a,b]=1.0
    return T
D4=np.zeros((4,4,4))
for i in range(4): D4[i,i,i]=1.0
def unpack(x):
    return x[:28].reshape(4,7), x[28:56].reshape(4,7), x[56:].reshape(4,7)
def residual(x,T):
    A,B,C=unpack(x)
    return (np.einsum('ia,jb,kc,abc->ijk',A,B,C,T)-D4).ravel()
def search_family(fam,seeds=(1,2,3,4,5),restarts=8,max_nfev=2500):
    T=build_T(fam)
    recs=[]
    for seed in seeds:
        rng=np.random.default_rng(seed)
        for r in range(restarts):
            x0=rng.normal(scale=1.0,size=84)
            sol=least_squares(residual,x0,args=(T,),method='trf',max_nfev=max_nfev,ftol=1e-15,xtol=1e-15,gtol=1e-15)
            res=float(np.linalg.norm(sol.fun))
            rec={'seed':seed,'restart':r,'residual':res}
            if res<1e-10:
                J=sol.jac
                sv=np.linalg.svd(J,compute_uv=False)
                rank=int(np.sum(sv>1e-7*max(sv[0],1e-300)))
                rec['sv_min']=float(sv[-1]); rec['sv_max']=float(sv[0]); rec['jacobian_numeric_rank']=rank
                rec['x']=[float(v) for v in sol.x]
            recs.append(rec)
            print(fam,seed,r,'res',res, rec.get('jacobian_numeric_rank'),flush=True)
    return recs
if __name__=='__main__':
    out={}
    for fam in ['357','367','567']:
        recs=search_family(fam,seeds=(1,2),restarts=4)
        good=[r for r in recs if 'jacobian_numeric_rank' in r]
        out[fam]={'runs':recs,'max_numeric_rank':max([r['jacobian_numeric_rank'] for r in good],default=None),'num_converged':len(good)}
        print('SUMMARY',fam,out[fam]['max_numeric_rank'],len(good),flush=True)
    os.makedirs(os.path.join(HERE,'..','outputs'),exist_ok=True)
    with open(os.path.join(HERE,'..','outputs','numeric_general_o34.json'),'w') as f:
        json.dump(out,f)
