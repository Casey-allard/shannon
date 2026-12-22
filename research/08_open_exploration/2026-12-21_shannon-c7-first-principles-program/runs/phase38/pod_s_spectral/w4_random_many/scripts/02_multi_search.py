#!/usr/bin/env python3
"""Phase38: random multi-weight mixtures common-base and K0 cosets."""
import importlib.util,json,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location('cm',ROOT/'scripts'/'01_common_mix.py');cm=importlib.util.module_from_spec(spec);spec.loader.exec_module(cm)
spec2=importlib.util.spec_from_file_location('ce',ROOT.parents[2]/'phase37/pod_s_spectral/w4_other_P9/scripts/01_coset_eval.py');ce=importlib.util.module_from_spec(spec2);spec2.loader.exec_module(ce)
OUT=ROOT/'outputs'/'02_multi_search.json';rng=np.random.default_rng(383838)
cev=cm.CommonEval();all_s=[(a,b) for a in range(7) for b in range(7)]
out={'pure_all49':{},'common_mix':[],'K0_coset_random':[],'tested':0};t0=time.time()
# pure all49 values already computed quickly
pure=[]
for s in all_s:
    r=cev.evaluate(cev.make_q([s],[1.0]));pure.append({'s':list(s),'R2':r['R2'],'R_phi':r['R_phi']})
out['pure_all49']={'count':49,'min_R2':min(pure,key=lambda x:x['R2']),'min_Rphi':min(pure,key=lambda x:x['R_phi']),'rows':pure}
print('pure done wall',time.time()-t0,flush=True)
def run_mix(m,trials=0):
    for t in range(trials):
        # include baseline s=(1,6) half the time
        if t%2==0:
            rest=list(set(all_s)-{(1,6)});idx=rng.choice(len(rest),size=m-1,replace=False);cs=[(1,6)]+[rest[int(i)] for i in idx]
        else:
            idx=rng.choice(len(all_s),size=m,replace=False);cs=[all_s[int(i)] for i in idx]
        al=rng.choice([.2,.5,1,2]);w=rng.dirichlet(np.ones(m)*al);q=cev.make_q(cs,w);t1=time.time();r=cev.evaluate(q);out['tested']+=1
        rec={'m':m,'crystals':[list(s) for s in cs],'weights':w.tolist(),'support':r['support_size'],'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':float(r['R_full']),'E':r['E'],'time':time.time()-t1}
        out['common_mix'].append(rec)
        print('mix',m,t,'wall',time.time()-t0,'support',r['support_size'],'R2',r['R2'],'Rphi',r['R_phi'],flush=True)
run_mix(3,10);run_mix(5,5);run_mix(10,1)
# m20 one sample only if time budget appears okay? skip to avoid long; note coverage
# K0 coset-simplex random q supports 10,20
K0=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64);ev0=ce.CosetEval(K0)
for m in (10,20):
    for t in range(3 if m==10 else 2):
        supp=rng.choice(343,size=m,replace=False);w=rng.dirichlet(np.ones(m));q={int(c):float(wi) for c,wi in zip(supp,w)}
        t1=time.time();r=ev0.evaluate(q);out['tested']+=1;rec={'m':m,'support':r['support'],'weights':w.tolist(),'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':r['R_full'],'E':r['E'],'time':time.time()-t1};out['K0_coset_random'].append(rec)
        print('coset m',m,'wall',time.time()-t0,'R2',r['R2'],'Rphi',r['R_phi'],'time',time.time()-t1,flush=True)
bestR2=min([x for x in out['common_mix']+out['K0_coset_random']],key=lambda x:x['R2']);bestPhi=min([x for x in out['common_mix']+out['K0_coset_random']],key=lambda x:x['R_phi'])
out.update({'wall':time.time()-t0,'best_R2_mixture':bestR2,'best_Rphi_mixture':bestPhi,'baseline_R2':0.006290758767102833,'baseline_Rphi':0.516431574789006,'no_lower_R2':bestR2['R2']>=0.006290758767102833,'no_lower_Rphi':bestPhi['R_phi']>=0.429682791149131})
OUT.write_text(json.dumps(out,indent=2)+'\n');print('best mixture R2',bestR2['R2'],'Rphi',bestPhi['R_phi'],'wall',time.time()-t0);print('wrote',OUT)
