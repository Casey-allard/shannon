#!/usr/bin/env python3
r"""Phase37 optimize same-K coset-simplex q mixtures over343 cosets for C0,C1.
Includes all pair midpoints, pair t-grids for selected differences, random sparse
Dirichlet and coordinate weight descent. Sparse row evaluator validated at vertices."""
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
import importlib.util
spec=importlib.util.spec_from_file_location('cm',HERE/'01_coset_mixture.py'); CM=importlib.util.module_from_spec(spec); spec.loader.exec_module(CM)
rng=np.random.default_rng(20261237); P=7
out={'setup':'same-K coset simplex q on343 cosets; p(y)=q_coset/H; sparse exact row DP; all vertices equivalent by translation; validated C0 vertex R2=.006290758767,Rphi=.516431574789; C1 .26145148765/.429682791139','keys':{}}
for nm,Krows in [('C0',CM.K0),('C1',CM.K1)]:
    digs,code=CM.make_K(Krows); syn=digs; t0=time.time(); cache={}; evals=[0]
    def ev(q):
        qq={int(a):float(w) for a,w in q.items() if w>1e-16}; tot=sum(qq.values()); qq={a:w/tot for a,w in qq.items()}
        key=tuple(sorted((a,round(w,14)) for a,w in qq.items()))
        if key in cache: return cache[key]
        r=CM.evaluate_q(qq,syn); r['q']=qq; cache[key]=r; evals[0]+=1; return r
    r0=ev({0:1.0}); best={'R2':(r0['R2'],{0:1.0}),'R_phi':(r0['R_phi'],{0:1.0}),'R_J':(r0['R_J'],{0:1.0}),'R_full':(r0['R_full'],{0:1.0})}
    bestI={'R2':(1e9,None),'R_phi':(1e9,None)}  # among non-vertices
    def consider(r):
        q=r['q']; nonvertex=len(q)>1
        for k in best:
            if r[k]<best[k][0]: best[k]=(r[k],q)
        if nonvertex:
            for k in bestI:
                if r[k]<bestI[k][0]: bestI[k]=(r[k],q)
    print('KEY',nm,'vertex', {k:r0[k] for k in ['R2','R_phi','R_J','R_full']},flush=True)
    # all pair midpoints
    for s in range(1,343):
        consider(ev({0:0.5,s:0.5}))
    print(' pair midpoints done evals',evals,'bestI',bestI,'sec',round(time.time()-t0,1),flush=True)
    # pair t grid for 12 diverse differences (include small coset Hamming/some chosen)
    diffs=list(range(1,343)); picks=list(rng.choice(diffs,12,replace=False))
    for s in picks:
        for t in np.linspace(0.05,0.95,19):
            consider(ev({0:float(1-t),int(s):float(t)}))
    # random sparse k=3..8
    for k in [3,4,5,6,8]:
        for _ in range(120):
            sup=rng.choice(343,k,replace=False); ws=rng.dirichlet(np.ones(k))
            consider(ev({int(a):float(w) for a,w in zip(sup,ws)}))
    print(' random sparse done evals',evals,'bestI',bestI,'sec',round(time.time()-t0,1),flush=True)
    # coordinate descent on weights for best support from bestI R2 and Rphi (weight transfers / random perturbations)
    def optimize_weights(q0,obj,iters=60):
        q=dict(q0)
        # add random weights to support? keep support
        cur=ev(q)[obj]
        for it in range(iters):
            s=list(q.keys()); improved=False
            # transfer delta from i to j or perturb pair
            for _ in range(30):
                i,j=rng.choice(s,2,replace=False); delta=float(rng.uniform(0.02,0.25))
                q2=dict(q); q2[i]=q[i]*(1-delta); q2[j]=q[j]+q[i]*delta
                q2={a:w for a,w in q2.items() if w>1e-14}
                r=ev(q2)
                if r[obj]<cur-1e-12: cur=r[obj]; q=q2; consider(r); improved=True; break
            if not improved: break
        return q,cur
    for obj in ['R2','R_phi']:
        qstart=bestI[obj][1] if bestI[obj][1] is not None else {0:0.5,1:0.5}
        qo,vo=optimize_weights(qstart,obj)
        if vo<bestI[obj][0]: bestI[obj]=(vo,qo)
    print(' optimize done evals',evals,'bestI',bestI,'best',best,'sec',round(time.time()-t0,1),flush=True)
    rec={'Krows':Krows,'vertex':{k:r0[k] for k in ['R2','R_phi','R_J','R_full','Ea','C_full','target','Z']},'evals':evals[0],'seconds':round(time.time()-t0,1),'best_overall':{},'best_nonvertex':{}}
    for k in best:
        r=ev(best[k][1]); rec['best_overall'][k]={'value':r[k],'q':r['q'],'support':r['support'],'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':r['R_full'],'Ea':r['Ea']}
    for k in bestI:
        r=ev(bestI[k][1]); rec['best_nonvertex'][k]={'value':r[k],'q':r['q'],'support':r['support'],'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':r['R_full'],'Ea':r['Ea']}
    out['keys'][nm]=rec
    with open(OUT/'02_cosets_search.json','w') as f: json.dump(out,f,indent=2)
print('DONE',flush=True)
