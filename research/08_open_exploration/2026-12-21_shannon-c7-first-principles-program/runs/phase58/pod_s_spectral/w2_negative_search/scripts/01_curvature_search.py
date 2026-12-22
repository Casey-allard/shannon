#!/usr/bin/env python3
r"""Phase58: curvature scan around C1 coset vertex and multi-coset local search for Rphi."""
import itertools,json,math,sys,time,importlib.util
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
spec=importlib.util.spec_from_file_location('cm',root/'phase37/pod_s_spectral/w2_mixtures_opt/scripts/01_coset_mixture.py'); CM=importlib.util.module_from_spec(spec); spec.loader.exec_module(CM)
K=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]
digs,code=CM.make_K(K); r0=CM.evaluate_q({0:1.0},digs); R0=r0['R_phi']; R20=r0['R2']; print('VERTEX',R0,R20,flush=True)
out={'vertex':{'Rphi':R0,'R2':R20,'R_J':r0['R_J'],'R_full':r0['R_full'],'Ea':r0['Ea']},'K':K}
# curvature along all342 rays: evaluate t small 0.002,0.005,0.01, plus 0.02 maybe
t1=0.002; t2=0.005; t3=0.01; tmid=0.5
rays={}; neg=[]; minmid=(1e9,None); t0=time.time(); ev=0
def evq(q):
 global ev
 ev+=1; return CM.evaluate_q(q,digs)
for c in range(1,343):
    pts=[]
    for t in [t1,t2,t3]:
        rr=evq({0:1.0-t,c:t}); pts.append(rr['R_phi'])
    # quadratic fit R=R0+a t + .5 b t2 through three points least squares
    A=np.array([[t,t*t*0.5] for t in [t1,t2,t3]]); y=np.array(pts)-R0
    coef=np.linalg.lstsq(A,y,rcond=None)[0]; a=float(coef[0]); b=float(coef[1])
    rm=evq({0:1.0-tmid,c:tmid}); rmin=min(pts+[rm['R_phi']])
    rays[c]={'t1':pts[0],'t2':pts[1],'t3':pts[2],'midR':rm['R_phi'],'midR2':rm['R2'],'slope':a,'curv':b,'min_seen':rmin}
    if b<0: neg.append((b,c,a,rmin))
    if rm['R_phi']<minmid[0]: minmid=(rm['R_phi'],c,rm['R2'])
    if c%100==0: print('ray',c,'negcount',len(neg),'sec',round(time.time()-t0,1),flush=True)
print('rays done ev',ev,'sec',round(time.time()-t0,1),'negcurv count',len(neg),'minmid',minmid,flush=True)
neg.sort(); out['rays']={'count':342,'negative_curvature_count':len(neg),'most_negative':[{'c':c,'curv':b,'slope':a,'min_seen':m} for b,c,a,m in neg[:20]],'all_records':{str(c):v for c,v in rays.items()},'min_mid':{'value':minmid[0],'c':minmid[1],'R2':minmid[2]},'seconds':round(time.time()-t0,1)}
# any ray on finer larger t for top negative curvature cosets
check=[]
for b,c,a,m in neg[:20]:
    vals=[]
    for t in [0.05,0.1,0.2,0.3,0.4,0.6,0.8,0.9,0.99]:
        rr=evq({0:1.0-t,c:t}); vals.append((t,rr['R_phi'],rr['R2']))
    mn=min(vals,key=lambda z:z[1]); check.append({'c':c,'curv':b,'slope':a,'min':mn,'vals':vals})
out['rays']['top_negative_refine']=check
print('refined top negatives min overall',min((z['min'][1],z['c']) for z in check),flush=True)
# multi-coset optimization. support groups: (i) vertex+top negcurv cosets + small slope cosets, (ii) random supports k=3,5,10
slopes={c:v['slope'] for c,v in rays.items()}; small=[c for c in sorted(slopes,key=lambda c:slopes[c])[:8]]; negc=[c for b,c,a,m in neg[:8]]
supports=[]; supports.append([0]+small[:2]); supports.append([0]+negc[:2]); supports.append([0]+negc[:2]+small[:2])
rng=np.random.default_rng(20261258)
for _ in range(8): supports.append([0]+[int(x) for x in rng.choice(np.arange(1,343),4,replace=False)])
best=(R0,{0:1.0},r0); traj=[]; optcount=0
for si,sup in enumerate(supports):
    sup=list(dict.fromkeys(sup)); k=len(sup)
    def unpack(x):
        w=np.maximum(np.asarray(x,float),0); s=w.sum(); w=np.full(k,1.0/k) if s<1e-14 else w/s; return {sup[j]:float(w[j]) for j in range(k)}
    def f(x): return evq(unpack(x))['R_phi']
    # a few random starts SLSQP on weights (simplex via bounds+sum)
    starts=[np.ones(k)/k]+[rng.dirichlet(np.ones(k)) for _ in range(2)]
    for st in starts:
        try:
            res=minimize(f,st,method='SLSQP',bounds=[(0,1)]*k,constraints={'type':'eq','fun':lambda x:float(np.sum(x)-1)},options={'maxiter':15,'ftol':1e-9,'disp':False})
            q=unpack(res.x); rr=evq(q); optcount+=1
            if rr['R_phi']<best[0]-1e-14:
                best=(rr['R_phi'],q,rr); print('NEW BEST',best[0],q,flush=True)
            traj.append({'support':sup,'fun':float(res.fun),'Rphi':rr['R_phi'],'R2':rr['R2'],'nit':int(getattr(res,'nit',0))})
        except Exception as e: traj.append({'error':repr(e)})
    print('support',si,sup,'best',best[0],'evals',ev,'sec',round(time.time()-t0,1),flush=True)
# coordinate/random local search from best interior/random: pair transfers on sparse supports k=5,10 with hillclimb
for k in [5,10]:
    for trial in range(3):
        sup=[0]+[int(x) for x in rng.choice(np.arange(1,343),k-1,replace=False)]; w=rng.dirichlet(np.ones(k)); q={sup[j]:float(w[j]) for j in range(k)}; rr=evq(q); cur=rr['R_phi']
        for step in range(30):
            i,j=rng.choice(k,2,replace=False); delta=float(rng.uniform(-0.1,0.1)); q2=dict(q); q2[sup[i]]=q[sup[i]]+delta; q2[sup[j]]=q[sup[j]]-delta
            if q2[sup[i]]<0 or q2[sup[j]]<0: continue
            rr2=evq(q2)
            if rr2['R_phi']<cur-1e-12: q=q2; rr=rr2; cur=rr2['R_phi']
            if rr2['R_phi']<best[0]-1e-14: best=(rr2['R_phi'],q2,rr2); print('NEW BEST random local',best[0],flush=True)
out['optimization']={'supports_tested':len(supports),'evals_total':ev,'seconds':round(time.time()-t0,1),'best_Rphi':{'value':best[0],'q':best[1],'R2':best[2]['R2'],'R_J':best[2]['R_J'],'R_full':best[2]['R_full'],'Ea':best[2]['Ea'],'delta_vs_vertex':best[0]-R0},'trajectory':traj[:50],'n_negcurv':len(neg)}
json.dump(out,open(OUT/'01_curvature_search.json','w'),indent=2); print('DONE ev',ev,'best',best[0],'negcurv',len(neg),flush=True)
