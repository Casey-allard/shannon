import json,time,importlib.util,numpy as np
from seed_data import K27
HERE='.'; OUT='../outputs'; import os,importlib.util
spec=importlib.util.spec_from_file_location('lib','n27_full_lib.py'); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
spec2=importlib.util.spec_from_file_location('hb','hit_bitmask.py'); hb=importlib.util.module_from_spec(spec2); spec2.loader.exec_module(hb)
t0=time.time(); h=hb.hit_counts_bitmask(K27,split=4); print('HIT',h,flush=True); t=time.time(); D,wt=lib.buildD(K27); w=lib.n27.weights_from_wt(wt); s=lib.stats_fast_safe(D,w,27); print('D',len(D),'Z',float(w.sum()),'Rphi',s['R_phi'],'R2',s['R2'],'RJ',s['R_J'],'Rfull',s['R_full'],'Ea',s['E_a'],'target',s['target'],'Cfull',s['C_full'],'sec',round(time.time()-t,2),flush=True)
out={'K27_original':K27.tolist(),'order':list(range(27)),'rank':9,'D':int(len(D)),'Z':float(w.sum()),'bitmask_hitting':h,'stats_safe':s,'seconds':round(time.time()-t0,2)}; json.dump(out,open(os.path.join(OUT,'01_seed_validation.json'),'w'),indent=1)
