#!/usr/bin/env python3
"""Phase37: random sparse coset-simplex q search for K0/K1, plus K1 single-coset scan."""
import importlib.util,json,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location('ce',ROOT/'scripts'/'01_coset_eval.py');ce=importlib.util.module_from_spec(spec);spec.loader.exec_module(ce)
OUT=ROOT/'outputs'/'03_random_q.json'
K0=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
K1=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
rng=np.random.default_rng(373737);out={};t0=time.time();total=0
for name,K in [('K0',K0),('K1',K1)]:
    ev=ce.CosetEval(K);base=ev.evaluate({0:1.0});bestR2=dict(base,support=[0],weights=[1.0],meta='delta0');bestPhi=bestR2.copy();recs=[];cnt=0
    # random sparse q supports 2..6
    for s in (2,3,4,5,6):
        for t in range(40):
            supp=list(rng.choice(343,size=s,replace=False));al=rng.choice([.05,.2,.5,1,2]);w=rng.dirichlet(np.ones(s)*al)
            q={int(c):float(wi) for c,wi in zip(supp,w)};r=ev.evaluate(q);cnt+=1;r['meta']=f'random_s{s}';recs.append(r)
            if r['R2']<bestR2['R2']:bestR2=r.copy()
            if r['R_phi']<bestPhi['R_phi']:bestPhi=r.copy()
    # small eps additions around delta0 with 2-3 random cosets
    for t in range(100):
        s=int(rng.integers(1,4));supp=list(rng.choice([c for c in range(1,343)],size=s,replace=False));tot=rng.choice([1e-4,.001,.01,.05,.2]);w=rng.dirichlet(np.ones(s));q={0:1-float(tot)}
        for c,wi in zip(supp,w):q[int(c)]=float(tot*wi)
        r=ev.evaluate(q);cnt+=1;r['meta']='perturb_delta0';recs.append(r)
        if r['R2']<bestR2['R2']:bestR2=r.copy()
        if r['R_phi']<bestPhi['R_phi']:bestPhi=r.copy()
    out[name]={'baseline':base,'best_R2':bestR2,'best_R_phi':bestPhi,'tested':cnt,'lower_R2_count':sum(r['R2']<base['R2']-1e-12 for r in recs),'lower_Rphi_count':sum(r['R_phi']<base['R_phi']-1e-12 for r in recs),'topR2':sorted(recs,key=lambda r:r['R2'])[:10],'topRphi':sorted(recs,key=lambda r:r['R_phi'])[:10]}
    total+=cnt;print(name,'tested',cnt,'base R2',base['R2'],'base Rphi',base['R_phi'],'bestR2',bestR2['R2'],'bestPhi',bestPhi['R_phi'],'wall',time.time()-t0,flush=True)
# K1 single coset scan epslist
ev1=ce.CosetEval(K1);b1=ev1.evaluate({0:1.0});bestR2=dict(b1,meta='delta0');bestPhi=dict(b1,meta='delta0');cnt=0
for c in range(1,343):
    for eps in [1e-5,1e-4,1e-3,.01,.05,.2]:
        r=ev1.evaluate({0:1-eps,c:eps});cnt+=1
        if r['R2']<bestR2['R2']:bestR2=dict(r,c=c,eps=eps)
        if r['R_phi']<bestPhi['R_phi']:bestPhi=dict(r,c=c,eps=eps)
out['K1_single_coset']={'tested':cnt,'best_R2':bestR2,'best_R_phi':bestPhi,'base':b1}
out['total_tested']=total+cnt;out['wall']=time.time()-t0
OUT.write_text(json.dumps(out,indent=2)+'\n')
print('K1 single tested',cnt,'bestRphi',bestPhi['R_phi'],'bestR2',bestR2['R2'],'wall',time.time()-t0);print('wrote',OUT)
