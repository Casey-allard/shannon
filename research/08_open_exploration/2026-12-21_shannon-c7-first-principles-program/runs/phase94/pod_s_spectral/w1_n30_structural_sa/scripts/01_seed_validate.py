import json,os,time,importlib.util
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n30_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib); U1=lib.U1
spec=importlib.util.spec_from_file_location('hb',os.path.join(HERE,'hit_bitmask.py')); hb=importlib.util.module_from_spec(spec); spec.loader.exec_module(hb)
t0=time.time(); D,wt=lib.buildD_baseline(); w=lib.weights_from_wt(wt); t=time.time(); s=lib.stats_fast_safe(D,w,30); ts=round(time.time()-t,2); print('D',len(D),'Z',float(w.sum()),'Rphi',s['R_phi'],'R2',s['R2'],'RJ',s['R_J'],'Rfull',s['R_full'],'Ea',s['E_a'],'target',s['target'],'Cfull',s['C_full'],'statssec',ts,flush=True)
t=time.time(); h=hb.hit_counts_bitmask(lib.K30,split=4); th=round(time.time()-t,2); print('HIT',h,'sec',th,flush=True)
out={'K30_original':lib.K30.tolist(),'order':list(range(30)),'rank':10,'D':int(len(D)),'Z':float(w.sum()),'stats_safe':s,'bitmask_hitting':h,'timings':{'stats_sec':ts,'hit_sec':th,'total_sec':round(time.time()-t0,2)}}; json.dump(out,open(os.path.join(OUT,'01_seed_validate.json'),'w'),indent=1); print('DONE',out['timings'],flush=True)
