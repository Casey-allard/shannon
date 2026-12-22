#!/usr/bin/env python3
"""Phase58/w4: Hessian/curvature and local search at n9 C1 coset vertex q=delta0."""
import importlib.util,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location('ce37',ROOT.parents[2]/'phase37/pod_s_spectral/w4_other_P9/scripts/01_coset_eval.py');ce=importlib.util.module_from_spec(spec);spec.loader.exec_module(ce)
OUT=ROOT/'outputs'/'01_hessian.json';rng=np.random.default_rng(585858)
K1=np.array([[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
ev=ce.CosetEval(K1);t0=time.time();f0=ev.evaluate({0:1.0});print('base Rphi',f0['R_phi'],'R2',f0['R2'],flush=True)
out={'base':{'R_phi':f0['R_phi'],'R2':f0['R2'],'R_J':f0['R_J'],'R_full':f0['R_full']},'wall':None}
# helper evaluate q with support dict and normalize
def eval_q(q):
    r=ev.evaluate({int(k):float(v) for k,v in q.items() if v>1e-15});return r
# (a) ray curvature all342 cosets: f(t) at t grid .001,.003,.01,.03 fit quadratic f=f0+a t+b t2 -> f''=2b
ts=np.array([0.001,0.003,0.01,0.03]);X=np.column_stack([np.ones(len(ts)),ts,ts*ts]);Xinv=np.linalg.pinv(X)
rays=[];t1=time.time()
for c in range(1,343):
    vals=[]
    for t in ts:
        r=eval_q({0:1-t,c:t});vals.append(r['R_phi'])
    coef=Xinv@np.array(vals);a,b=coef[1],coef[2];rays.append({'c':c,'slope':float(a),'curv':float(2*b),'values':[float(x) for x in vals]})
    if c%100==0:print('ray',c,'time',round(time.time()-t1,2),flush=True)
curvs=np.array([r['curv'] for r in rays]);slopes=np.array([r['slope'] for r in rays]);neg=sum(1 for x in curvs if x<0)
print('rays done',time.time()-t1,'negcurv',neg,'mincurv',curvs.min(),'argmin',rays[int(np.argmin(curvs))]['c'],'mslope',slopes.min(),flush=True)
out['rays']={'tested':342,'t_grid':ts.tolist(),'negative_curvature_count':int(neg),'min_curvature':float(curvs.min()),'max_curvature':float(curvs.max()),'median_curvature':float(np.median(curvs)),'min_slope':float(slopes.min()),'most_negative':sorted(rays,key=lambda r:r['curv'])[:15],'rays':rays}
# (b) random sparse tangent directions: q(t)=(1-t)delta0+t w, w in Delta_S, w0=0; v=w-delta0.
# f(t)=f0 + t*linear + t^2*quad; fit quadratic using ts_small [1e-3,3e-3,1e-2] plus maybe .003? use4 t [.0005,.001,.003,.01]
ts2=np.array([0.0005,0.001,0.003,0.01]);X2=np.column_stack([np.ones(len(ts2)),ts2,ts2*ts2]);X2i=np.linalg.pinv(X2)
dirs=[];t2=time.time();count=0
for k in [3,4,5,6,8,10]:
    for tr in range(30 if k<=6 else 15):
        supp=[int(c) for c in rng.choice(np.arange(1,343),size=k,replace=False)]
        alpha=rng.choice([.3,1,3]);w=rng.dirichlet(np.ones(k)*alpha);qbase={c:float(v) for c,v in zip(supp,w)}
        vals=[];ok=True
        for t in ts2:
            q={0:1-t};q.update({c:t*w[i] for i,c in enumerate(supp)});r=eval_q(q);vals.append(r['R_phi']);count+=1
        coef=X2i@np.array(vals);lin,quad=coef[1],coef[2]
        # v^T H v = 2*quad
        dirs.append({'k':k,'support':supp,'weights':w.tolist(),'linear':float(lin),'quad':float(quad),'curvature_vHv':float(2*quad),'values':[float(x) for x in vals]})
print('random dirs done',count,'eval','time',time.time()-t2,flush=True)
dirs_sorted=sorted(dirs,key=lambda d:d['curvature_vHv']);negd=[d for d in dirs if d['curvature_vHv']<0]
print('dirs',len(dirs),'negcurv',len(negd),'mink',dirs_sorted[0]['curvature_vHv'],'k',dirs_sorted[0]['k'],flush=True)
out['tangent_dirs']={'count':len(dirs),'eval_count':count,'negative_curvature_count':len(negd),'min_vHv':dirs_sorted[0]['curvature_vHv'],'max_vHv':dirs_sorted[-1]['curvature_vHv'],'median_vHv':float(np.median([d['curvature_vHv'] for d in dirs])),'most_negative':dirs_sorted[:20]}
# (c) line searches along top negative curvature directions (support w)
line_results=[];best=None
for d in dirs_sorted[:10]:
    if d['curvature_vHv']>=0:break
    supp=d['support'];w=d['weights'];bestline=None
    for t in [.001,.003,.01,.03,.05,.1,.2,.3,.5,.7,.9,1.0]:
        q={0:1-t};q.update({c:t*w[i] for i,c in enumerate(supp)});r=eval_q(q);count+=1
        if bestline is None or r['R_phi']<bestline['R_phi']:bestline=dict(r,t=t);bestline['q']={str(k):float(v) for k,v in q.items() if v>1e-15}
    line_results.append({'dir':d,'best':bestline});print('line direction k',d['k'],'curv',d['curvature_vHv'],'bestRphi',bestline['R_phi'],'t',bestline['t'],'time',round(time.time()-t0,2),flush=True)
    if best is None or bestline['R_phi']<best['R_phi']:best=dict(bestline,curvature=d['curvature_vHv'],support=supp,weights=w)
out['line_search']={'results':line_results,'best':best}
out['best_overall']=best if best and best['R_phi']<f0['R_phi'] else {'R_phi':f0['R_phi'],'R2':f0['R2'],'note':'no improvement over delta0'}
out['below_base']=bool(best and best['R_phi']<f0['R_phi']-1e-12);out['Rphi_le0']=bool(best and best['R_phi']<=0);out['wall']=time.time()-t0
OUT.write_text(json.dumps(out,indent=2)+'\n');print('best line Rphi',out['best_overall'].get('R_phi'),'below_base',out['below_base'],'wall',time.time()-t0);print('wrote',OUT)
