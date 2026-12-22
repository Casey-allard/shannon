import json,os,time,importlib.util
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n18_search_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
t=time.time(); rec,info=lib.eval_full(lib.K18seed); rec['seconds']=round(time.time()-t,3); rec['K18_original']=lib.K18seed.tolist(); rec['order']=list(range(18)); json.dump(rec,open(os.path.join(OUT,'01_seed_validation.json'),'w'),indent=1); print('SEED',rec['D'],rec['Z'],rec['R_phi'],rec['R2'],rec['R_J'],rec['hitting_bad'],'sec',rec['seconds'],flush=True)
