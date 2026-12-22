"""04_family_A_known.py -- subsets of known C0..C4 (+ random common-base shear) m=3,m=5."""
import importlib.util,json,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('mlib',os.path.join(HERE,'m_mixture_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
def main():
 t0=time.time(); out={'family':'A_known_C0_to_C4','runs':{}}; infos={k:lib.crystal_info(np.array(lib.comps_raw[k],dtype=int)) for k in ['C0','C1','C2','C3','C4']}
 # random common-base shear s=(2,3)
 K0=np.array(lib.comps_raw['C0'],dtype=int); K4=np.array(lib.comps_raw['C4'],dtype=int); ph0=np.stack([K0[0,6:],K0[1,6:]],axis=1); ph4=np.stack([K4[0,6:],K4[1,6:]],axis=1); ph=(2*ph0+3*ph4)%7
 Kr=np.zeros((3,9),dtype=int); Kr[0,:6]=K0[0,:6]; Kr[1,:6]=K0[1,:6]; Kr[0,6:]=ph[:,0]; Kr[1,6:]=ph[:,1]; Kr[2,6:]=K0[2,6:]; infos['R23']=lib.crystal_info(Kr)
 rng=np.random.default_rng(20261240)
 cases=[('m3_C0_C4_C1',['C0','C4','C1']),('m3_C0_C4_R23',['C0','C4','R23']),('m3_C0_C2_C3',['C0','C2','C3']),('m5_all_equal',['C0','C1','C2','C3','C4'])]
 for nm,names in cases:
  t=time.time(); pr=lib.prepare_m([infos[x] for x in names]); ptime=time.time()-t; runs=[]
  w=[1/len(names)]*len(names); te=time.time(); st=lib.eval_m(pr,w); runs.append({'name':'equal','weights':w,'seconds_eval':round(time.time()-te,2),'stats':st}); print('A',nm,'prep',round(ptime,2),'eval',round(time.time()-te,2),'reps',pr['reps'],'Hdim',pr['H_dim'],'R2',st['R2'],'Rphi',st['R_phi'],'RJ',st['R_J'],'Rfull',st['R_full'],flush=True)
  if len(names)==3:
   w2=rng.dirichlet(np.ones(3)).tolist(); te=time.time(); st2=lib.eval_m(pr,w2); runs.append({'name':'dirichlet1','weights':w2,'seconds_eval':round(time.time()-te,2),'stats':st2}); print('A',nm,'dir eval',round(time.time()-te,2),'R2',st2['R2'],'Rphi',st2['R_phi'],flush=True)
  out['runs'][nm]={'names':names,'prep':{kk:pr[kk] for kk in ['H_dim','H_size','reps','prep_seconds']},'prep_wall':round(ptime,2),'runs':runs}
  json.dump(out,open(os.path.join(OUT,'04_family_A.json'),'w'),indent=1)
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'04_family_A.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
