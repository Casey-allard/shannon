"""03_family_C_cosets.py -- same-K coset mixtures of C0 (k=10,20,50)."""
import importlib.util,json,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('mlib',os.path.join(HERE,'m_mixture_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
def main():
 t0=time.time(); rng=np.random.default_rng(20261238); K0=np.array(lib.comps_raw['C0'],dtype=int); out={'family':'C_sameK_cosets','K0':K0.tolist(),'runs':{}}
 # generate distinct cosets by random shifts; dedupe syndrome K0 c
 chosen=[]; seen=set()
 while len(chosen)<50:
  c=rng.integers(0,7,size=9); syn=tuple(int(v) for v in (K0@c)%7)
  if syn in seen: continue
  seen.add(syn); chosen.append(c.tolist())
 for k in [10,20,50]:
  infos=[lib.crystal_info(K0,np.array(c,dtype=int)) for c in chosen[:k]]; t=time.time(); pr=lib.prepare_m(infos); ptime=time.time()-t
  runs=[]
  for nm,w in [('equal',[1/k]*k),('dirichlet1',rng.dirichlet(np.ones(k)).tolist())]:
   te=time.time(); st=lib.eval_m(pr,w); runs.append({'name':nm,'weights':w,'seconds_eval':round(time.time()-te,2),'stats':st}); print('C',k,nm,'prep',round(ptime,2),'eval',round(time.time()-te,2),'reps',pr['reps'],'R2',st['R2'],'Rphi',st['R_phi'],'RJ',st['R_J'],'Rfull',st['R_full'],'rowavg',st['row_support_avg_weighted'],flush=True)
  out['runs'][f'k{k}']={'cosets':chosen[:k],'prep':{kk:pr[kk] for kk in ['H_dim','H_size','reps','prep_seconds']},'prep_wall':round(ptime,2),'runs':runs}
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'03_family_C.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
