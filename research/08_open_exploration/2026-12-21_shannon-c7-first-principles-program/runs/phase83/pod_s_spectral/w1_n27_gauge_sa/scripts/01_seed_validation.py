import json,os,time,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n27_full_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
spec2=importlib.util.spec_from_file_location('hb',os.path.join(HERE,'hit_bitmask.py')); hb=importlib.util.module_from_spec(spec2); spec2.loader.exec_module(hb)
K=lib.n27.K27; t0=time.time(); h=hb.hit_counts_bitmask(K,split=4); print('BIT HIT',h,'sec',round(time.time()-t0,2),flush=True)
t=time.time(); D,wt=lib.buildD(K); w=lib.n27.weights_from_wt(wt); s=lib.stats_fast_safe(D,w,27); print('MITM D',len(D),'Z',float(w.sum()),'Rphi',s['R_phi'],'R2',s['R2'],'RJ',s['R_J'],'sec',round(time.time()-t,2),flush=True)
out={'K27_original':K.tolist(),'order':list(range(27)),'rank':9,'D':int(len(D)),'Z':float(w.sum()),'bitmask_hitting':h,'stats_safe':s,'MITM_method':'full-kernel split13+14 all F7^9 syndromes','seconds':round(time.time()-t0,2)}; json.dump(out,open(os.path.join(OUT,'01_seed_validation.json'),'w'),indent=1); print('DONE',out['seconds'])
