#!/usr/bin/env python3
"""Phase28: more local mutations around best n9 shear candidates."""
import importlib.util,json,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location('s',ROOT/'scripts'/'01_shear_search.py');s=importlib.util.module_from_spec(spec);spec.loader.exec_module(s)
prev=json.loads((ROOT/'outputs'/'01_shear_search.json').read_text());rng=np.random.default_rng(999)
out={'R2_start':prev['best_R2']['R2'],'Rphi_start':prev['best_R_phi']['R_phi']}
for target in ('R2','R_phi'):
    cur=prev['best_R2'] if target=='R2' else prev['best_R_phi']
    Kbest=np.array(cur['K']);v1=Kbest[0,:6];v2=Kbest[1,:6];phi=Kbest[:2,6:].T.copy();best=cur.copy();t0=time.time()
    for it in range(3000):
        ph=phi.copy(); # mutate one or two entries
        for _ in range(1 if it%3 else 2):
            i=rng.integers(0,3);j=rng.integers(0,2);ph[i,j]=(ph[i,j]+rng.integers(1,7))%7
        K=np.zeros((3,9),dtype=np.int64);K[0,:6]=v1;K[1,:6]=v2;K[0,6:]=ph[:,0];K[1,6:]=ph[:,1];K[2,6:]=[1,2,3]
        r=s.analyze(K)
        if r is None:continue
        if r[target]<best[target]:
            best=r.copy();best['base_key']=cur.get('base_key');best['phi']=ph.tolist();phi=ph
    out['best_'+target]={'value':best[target],'K':best['K'],'phi':best['phi'],'metrics':{k:best[k] for k in ('R2','R_phi','R_J','R_full','A_size')},'base_key':best.get('base_key'),'iters':3000,'wall':time.time()-t0}
    print(target,'best',best[target],best['phi'],'wall',time.time()-t0,flush=True)
(ROOT/'outputs'/'02_more_local.json').write_text(json.dumps(out,indent=2)+'\n');print('wrote')
