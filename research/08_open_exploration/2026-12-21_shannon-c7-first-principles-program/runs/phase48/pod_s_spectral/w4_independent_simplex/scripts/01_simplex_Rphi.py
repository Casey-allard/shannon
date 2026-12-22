#!/usr/bin/env python3
"""Phase48/w4: Rphi search over n9 coset simplices for multiple hitting planes."""
import importlib.util,json,math,pathlib,time
import numpy as np
from scipy.optimize import minimize
ROOT=pathlib.Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location('ce37',ROOT.parents[2]/'phase37/pod_s_spectral/w4_other_P9/scripts/01_coset_eval.py');ce=importlib.util.module_from_spec(spec);spec.loader.exec_module(ce)
OUT=ROOT/'outputs'/'01_simplex_Rphi.json';rng=np.random.default_rng(484848)
K0=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
K1=np.array([[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
def shear(s1,s2,line=(1,2,3)):
    return np.array([[4,5,0,2,5,1,s1,0,0],[5,3,4,5,5,6,s2,0,0],[0,0,0,0,0,0,*line]],dtype=np.int64)
planes={'C1_bestRphi':K1,'C0_baseline':K0,'shear_1_2':shear(1,2),'shear_2_5':shear(2,5),'shear_0_0':shear(0,0),'shear_1_3':shear(1,3)}
out={'planes':{},'wall':None};t0=time.time();best_global=None
for name,K in planes.items():
    ev=ce.CosetEval(K);base=ev.evaluate({0:1.0});print('plane',name,'base Rphi',base['R_phi'],'R2',base['R2'],flush=True)
    rec={'base':base,'slopes':{},'random_q':[],'opt':[]}
    # directional derivatives at delta0 for all342 cosets eps=1e-4
    slopes=[]
    for c in range(1,343):
        r=ev.evaluate({0:1-1e-4,c:1e-4});slopes.append((r['R_phi']-base['R_phi'])/1e-4);rec['random_q'].append(None) if False else None
    slopes=np.array(slopes);rec['direction_slopes']={'n':342,'min':float(slopes.min()),'max':float(slopes.max()),'mean':float(slopes.mean()),'negative_count':int(np.sum(slopes<0))};print(' slopes min',slopes.min(),'neg',np.sum(slopes<0),'wall',round(time.time()-t0,2),flush=True)
    # random sparse q supports 2..8 with Dirichlet weights
    bestRphi=base;bestR2=base;cnt=0;bestsupp=None
    for k in (2,3,4,5,6,8):
        for t in range(30):
            supp=list(rng.choice(343,size=k,replace=False));w=rng.dirichlet(np.ones(k)*rng.choice([.3,1,2]));q={int(c):float(wi) for c,wi in zip(supp,w)};r=ev.evaluate(q);cnt+=1
            if r['R_phi']<bestRphi['R_phi']:bestRphi=dict(r,meta='random',k=k)
            if r['R2']<bestR2['R2']:bestR2=dict(r,meta='random',k=k)
    print(' random done',cnt,'bestRphi',bestRphi['R_phi'],'wall',round(time.time()-t0,2),flush=True)
    # SLSQP optimize support k=2,3,4 random supports from best random / random cosets
    for k in (2,3,4):
        for rep in range(2):
            supp=[0]+[int(c) for c in rng.choice(np.arange(1,343),size=k-1,replace=False)]
            x0=rng.dirichlet(np.ones(k))
            def obj(x):
                x=np.maximum(x,1e-14);x=x/x.sum();r=ev.evaluate({c:float(v) for c,v in zip(supp,x)});return r['R_phi']
            res=minimize(obj,x0,method='Nelder-Mead',options={'maxiter':80,'xatol':1e-5,'fatol':1e-7})
            x=np.maximum(res.x,1e-14);x=x/x.sum();q={c:float(v) for c,v in zip(supp,x)};r=ev.evaluate(q);cnt+=1
            if r['R_phi']<bestRphi['R_phi']:bestRphi=dict(r,meta='NelderMead',k=k,support=supp,weights=x.tolist())
            if r['R2']<bestR2['R2']:bestR2=dict(r,meta='NelderMead',k=k,support=supp,weights=x.tolist())
            rec['opt'].append({'k':k,'support':supp,'weights':x.tolist(),'R_phi':r['R_phi'],'R2':r['R2'],'success':bool(res.success)})
    rec['tested']=cnt+342;rec['best_Rphi']=bestRphi;rec['best_R2']=bestR2;out['planes'][name]=rec
    if best_global is None or bestRphi['R_phi']<best_global['R_phi']:best_global=dict(bestRphi,plane=name)
    print(' done',name,'tested',rec['tested'],'bestRphi',bestRphi['R_phi'],'bestR2',bestR2['R2'],'wall',round(time.time()-t0,2),flush=True)
out['best_global']=best_global;out['below_n9_Rphi']=best_global['R_phi']<0.429682791149131;out['Rphi_le0']=best_global['R_phi']<=0;out['wall']=time.time()-t0;OUT.write_text(json.dumps(out,indent=2)+'\n');print('GLOBAL',best_global['R_phi'],best_global.get('plane'),'wall',time.time()-t0);print('wrote',OUT)
