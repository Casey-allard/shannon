#!/usr/bin/env python3
"""Phase37: scan q=(1-eps)delta0+eps delta_c over K0 cosets."""
import importlib.util,json,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location('ce',ROOT/'scripts'/'01_coset_eval.py');ce=importlib.util.module_from_spec(spec);spec.loader.exec_module(ce)
OUT=ROOT/'outputs'/'02_single_coset_scan.json'
K9=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
ev=ce.CosetEval(K9);t0=time.time();bestR2=None;bestPhi=None;records=[]
epslist=[1e-5,1e-4,1e-3,.003,.01,.03,.1,.25,.5]
for c in range(1,343):
    for eps in epslist:
        q={0:1-eps,c:eps};r=ev.evaluate(q)
        if bestR2 is None or r['R2']<bestR2['R2']:bestR2=dict(r,c=c,eps=eps)
        if bestPhi is None or r['R_phi']<bestPhi['R_phi']:bestPhi=dict(r,c=c,eps=eps)
        if r['R2']<0.006290758767102833-1e-12 or r['R_phi']<0.429682791149131-1e-12:
            records.append(dict(r,c=c,eps=eps))
out={'tested':342*len(epslist),'wall':time.time()-t0,'best_R2':bestR2,'best_R_phi':bestPhi,'improvement_candidates':records[:20],
     'lower_R2_count':sum(1 for r in records if r['R2']<0.006290758767102833),'lower_phi_count':sum(1 for r in records if r['R_phi']<0.429682791149131)}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('tested',out['tested'],'wall',out['wall']);print('bestR2',bestR2['R2'],bestR2['c'],bestR2['eps'],'bestPhi',bestPhi['R_phi'],bestPhi['c'],bestPhi['eps']);print('improve',len(records));print('wrote',OUT)
