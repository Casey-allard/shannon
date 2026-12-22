import json,os,time,importlib.util,numpy as np
from seed_data import A,B,C
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n9_search_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
out={}
for nm,K in [('A',A),('B',B),('C',C)]:
 t=time.time(); rec,info=lib.eval_full(K); rec['seconds']=round(time.time()-t,4); out[nm]=rec; print(nm,'D',rec['D'],'Rphi',rec['R_phi'],'R2',rec['R2'],'RJ',rec['R_J'],'Rfull',rec['R_full'],'Ea',rec['E_a'],'target',rec['target'],'Cfull',rec['C_full'],'sec',rec['seconds'],flush=True)
json.dump(out,open(os.path.join(OUT,'01_seed_validation.json'),'w'),indent=1)
