import time,importlib.util,json
spec=importlib.util.spec_from_file_location('lib','n9_search_lib.py'); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
t=time.time(); rec,info=lib.eval_full(lib.K9seed); print('NEW SEED',rec['D'],rec['Z'],rec['R_phi'],rec['R2'],rec['R_J'],rec['R_full'],rec['E_a'],rec['target'],rec['C_full'],rec['hitting_bad'],'sec',round(time.time()-t,4),flush=True)
rec['K9_original']=lib.K9seed.tolist(); rec['order']=list(range(9)); rec['seconds']=round(time.time()-t,4); json.dump(rec,open('../outputs/01_seed_validation.json','w'),indent=1)
