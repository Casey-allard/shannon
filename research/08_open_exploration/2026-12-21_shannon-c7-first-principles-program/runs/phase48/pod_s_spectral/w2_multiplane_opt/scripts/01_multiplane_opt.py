#!/usr/bin/env python3
r"""Phase48: continuous/local Rphi optimization over n9 coset simplices for several K planes.
Sparse exact row-DP evaluator CM from Phase37 w2 (read-only)."""
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, minimize_scalar
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
import importlib.util
spec=importlib.util.spec_from_file_location('cm',root/'phase37/pod_s_spectral/w2_mixtures_opt/scripts/01_coset_mixture.py'); CM=importlib.util.module_from_spec(spec); spec.loader.exec_module(CM)
P=7; rng=np.random.default_rng(20261248)
planes={
 'C0_n9bestR2':[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],
 'C1_n9bestRphi':[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],
 'C2_orbit6split':[[1,1,2,4,6,4,0,0,0],[5,3,2,1,5,6,0,0,0],[0,0,0,0,0,0,1,2,3]],
 'C3_orbit5split':[[0,2,3,1,1,0,0,0,0],[1,5,3,2,0,2,0,0,0],[0,0,0,0,0,0,1,2,3]],
 'C4_bestgap':[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]],
}
# common-base 49 shears: rows [v1|(s0,0,0)],[v2|(s1,0,0)],L
v1=[4,5,0,2,5,1]; v2=[5,3,4,5,5,6]; L9=[0,0,0,0,0,0,1,2,3]
common=[]
for s0 in range(P):
 for s1 in range(P):
  K=[[v1[0],v1[1],v1[2],v1[3],v1[4],v1[5],s0,0,0],[v2[0],v2[1],v2[2],v2[3],v2[4],v2[5],s1,0,0],L9]
  common.append((s0,s1,K))
# evaluate vertex Rphi for common-base49 via CM delta0
out={'vertex_baselines':{},'planes':{},'best_global':{'R_phi':1e9}}
def qvertex(K):
 digs,code=CM.make_K(K); r=CM.evaluate_q({0:1.0},digs); return r
# select 4 lowest Rphi common-base shears
cv=[]
for s0,s1,K in common:
 r=qvertex(K); cv.append((r['R_phi'],s0,s1,K,r))
cv.sort(key=lambda z:z[0])
print('common base lowest Rphi:',[(round(z[0],6),z[1],z[2]) for z in cv[:6]],flush=True)
for i,z in enumerate(cv[:4]):
 planes[f'common_s{z[1]}_{z[2]}']=z[3]
# main loop
for nm,K in planes.items():
    t0=time.time(); digs,code=CM.make_K(K); cache={}; evalc=[0]
    def ev(q):
        qq={int(a):float(w) for a,w in q.items() if w>1e-16}; tot=sum(qq.values()); qq={a:w/tot for a,w in qq.items()}
        key=tuple(sorted((a,round(w,13)) for a,w in qq.items()))
        if key in cache: return cache[key]
        r=CM.evaluate_q(qq,digs); r['q']=qq; cache[key]=r; evalc[0]+=1; return r
    rv=ev({0:1.0}); out['vertex_baselines'][nm]={'Rphi':rv['R_phi'],'R2':rv['R2'],'R_J':rv['R_J'],'R_full':rv['R_full'],'Ea':rv['Ea'],'D':None}
    bestPhi=(rv['R_phi'],{0:1.0},rv); bestR2=(rv['R2'],{0:1.0},rv)
    # mutable lists for best
    bp=[rv['R_phi'],{0:1.0},rv]; br=[rv['R2'],{0:1.0},rv]
    def consider2(q):
        r=ev(q)
        if r['R_phi']<bp[0]-1e-13: bp[0],bp[1],bp[2]=r['R_phi'],r['q'],r
        if r['R2']<br[0]-1e-13: br[0],br[1],br[2]=r['R2'],r['q'],r
    # pair directions s=1..343 sample 14 differences; optimize t and sample
    diffs=[int(x) for x in rng.choice(np.arange(1,343),14,replace=False)]
    pairbest=rv['R_phi']; pairarg=None
    for s in diffs:
        # golden minimize Rphi over t in [0,1], 8 evals plus endpoints maybe
        def f(t):
            return ev({0:1.0-float(t),s:float(t)})['R_phi']
        res=minimize_scalar(f,bounds=(0.01,0.99),method='bounded',options={'xatol':1e-3,'maxiter':12})
        for t in [res.x,0.001,0.01,0.05,0.1,0.5,0.9,0.99,0.999]:
            consider2({0:1.0-float(t),s:float(t)})
        rr=ev({0:1.0-float(res.x),s:float(res.x)})
        if rr['R_phi']<pairbest: pairbest=rr['R_phi']; pairarg=(s,float(res.x))
    # random sparse Dirichlet supports
    for k in [2,3,5,10,20,50]:
        ns={2:6,3:6,5:8,10:8,20:4,50:2}[k]
        for _ in range(ns):
            sup=rng.choice(343,k,replace=False); ws=rng.dirichlet(np.ones(k)); consider2({int(a):float(w) for a,w in zip(sup,ws)})
    # local swaps on best nonvertex? take a random sparse k=6 and do20 swap/coset perturbations
    sup0=rng.choice(343,6,replace=False); w0=rng.dirichlet(np.ones(6)); q0={int(a):float(w) for a,w in zip(sup0,w0)}; consider2(q0)
    for _ in range(20):
        sup=set(int(a) for a in rng.choice(343,6,replace=False)); ws=rng.dirichlet(np.ones(6)); consider2({int(a):float(w) for a,w in zip(sup,ws)})
    # SLSQP on a fixed support k=5 with best random? choose random support; objective Rphi weights -> q
    sup=[int(a) for a in rng.choice(343,5,replace=False)]; wstart=rng.dirichlet(np.ones(5)); 
    def unpack(x):
        ww=np.maximum(np.asarray(x,float),0); ss=ww.sum(); ww=ww/ss if ss>1e-15 else np.ones(5)/5; return {sup[j]:float(ww[j]) for j in range(5)}
    def fslsqp(x): return ev(unpack(x))['R_phi']
    cons={'type':'eq','fun':lambda x: float(np.sum(x)-1.0)}
    try:
        res=minimize(fslsqp,wstart,method='SLSQP',bounds=[(0,1)]*5,constraints=cons,options={'maxiter':8,'ftol':1e-8,'disp':False})
        consider2(unpack(res.x))
        optinfo={'success':bool(res.success),'message':str(res.message)[:80],'nit':int(getattr(res,'nit',0)),'fun':float(res.fun) if res.fun is not None else None}
    except Exception as e:
        optinfo={'error':repr(e)}
    # finalize plane rec
    nv=[(round(k,8),v['R2'],v['R_phi']) for k,v in []]
    rec={'K_rows':K,'vertex':{'Rphi':rv['R_phi'],'R2':rv['R2'],'R_J':rv['R_J'],'R_full':rv['R_full'],'Ea':rv['Ea']},'best_Rphi':{'value':bp[0],'q':bp[1],'R2':bp[2]['R2'],'R_J':bp[2]['R_J'],'R_full':bp[2]['R_full'],'Ea':bp[2]['Ea']},'best_R2':{'value':br[0],'q':br[1],'R_phi':br[2]['R_phi']},'pair_best_Rphi':pairbest,'pair_arg':pairarg,'slsqp':optinfo,'evals':evalc[0],'seconds':round(time.time()-t0,1)}
    out['planes'][nm]=rec
    if bp[0]<out['best_global']['R_phi']: out['best_global']={'R_phi':bp[0],'plane':nm,'q':bp[1],'R2':bp[2]['R2']}
    print(nm,'vertex',rv['R_phi'],'bestPhi',bp[0],'bestR2',br[0],'evals',evalc[0],'sec',rec['seconds'],'pair',pairbest,'slsqp',optinfo,flush=True)
    json.dump(out,open(OUT/'01_multiplane.json','w'),indent=2)
json.dump(out,open(OUT/'01_multiplane.json','w'),indent=2); print('DONE global',out['best_global'],flush=True)
