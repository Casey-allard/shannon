"""02_family_B_shears.py -- 49 common-base K6 shears (linear phi family including
C0 at s=(1,0), C4 at s=(0,1)); evaluate random subsets m=5,10,20.
"""
import importlib.util,itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('mlib',os.path.join(HERE,'m_mixture_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
def verify_hitting(K):
 co=np.array(list(itertools.product(range(7),repeat=3)),dtype=np.int8); Kv=(co.astype(np.int16)@K)%7; zero=np.all(Kv==0,axis=1); bad=np.sum((~zero)&(~np.any((Kv==3)|(Kv==4),axis=1))); return int(bad)
def main():
 t0=time.time(); K0=np.array(lib.comps_raw['C0'],dtype=int); K4=np.array(lib.comps_raw['C4'],dtype=int); v1=K0[0,:6]; v2=K0[1,:6]; L=K0[2,6:]
 ph0=np.stack([K0[0,6:],K0[1,6:]],axis=1); ph4=np.stack([K4[0,6:],K4[1,6:]],axis=1)
 fam=[]; infos=[]; bads=[]; Dsizes=[]
 for u in range(7):
  for v in range(7):
   ph=(u*ph0+v*ph4)%7; K=np.zeros((3,9),dtype=int); K[0,:6]=v1; K[1,:6]=v2; K[0,6:]=ph[:,0]; K[1,6:]=ph[:,1]; K[2,6:]=L
   fam.append({'s':[u,v],'basis':K.tolist(),'ph':ph.tolist()}); infos.append(lib.crystal_info(K)); bads.append(verify_hitting(K)); Dsizes.append(len(infos[-1]['synd'].get((0,0,0),[])))
 out={'family':'B_common_base_linear_phi','v1':v1.tolist(),'v2':v2.tolist(),'L':L.tolist(),'ph0':ph0.tolist(),'ph4':ph4.tolist(),'n_members':49,'all_hitting_bad':int(sum(bads)),'member_bad_list':bads,'D_sizes':Dsizes,'C0_index':[1,0],'C4_index':[0,1],'families':fams if False else [{'s':fam[u*7+v]['s'],'basis':fam[u*7+v]['basis']} for u in range(7) for v in range(7)],'runs':{}}
 rng=np.random.default_rng(20261239)
 # subsets indexes include C0 idx7? u*7+v: C0=(1,0)->7; C4=(0,1)->1
 for msz in [5,10,20]:
  need=[7,1]; rest=[i for i in range(49) if i not in need]; sel=need+[int(x) for x in rng.choice(rest,size=msz-2,replace=False)]
  t=time.time(); pr=lib.prepare_m([infos[i] for i in sel]); ptime=time.time()-t
  runs=[]
  for nm,w in [('equal',[1/msz]*msz)]+([('dirichlet1',rng.dirichlet(np.ones(msz)).tolist())] if msz<=10 else []):
   te=time.time(); st=lib.eval_m(pr,w); runs.append({'name':nm,'weights':w,'seconds_eval':round(time.time()-te,2),'stats':st}); print('B m',msz,nm,'prep',round(ptime,2),'eval',round(time.time()-te,2),'reps',pr['reps'],'Hdim',pr['H_dim'],'R2',st['R2'],'Rphi',st['R_phi'],'RJ',st['R_J'],'Rfull',st['R_full'],'rowavg',st['row_support_avg_weighted'],flush=True)
  out['runs'][f'm{msz}']={'indices':sel,'s_list':[fam[i]['s'] for i in sel],'bases':[fam[i]['basis'] for i in sel],'D_sizes':[Dsizes[i] for i in sel],'prep':{kk:pr[kk] for kk in ['H_dim','H_size','reps','prep_seconds']},'prep_wall':round(ptime,2),'runs':runs}
  # incremental save
  json.dump(out,open(os.path.join(OUT,'02_family_B.json'),'w'),indent=1)
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'02_family_B.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
