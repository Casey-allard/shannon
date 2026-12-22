"""02_lp_vertices.py -- first random-objective HiGHS vertices of full P6 face."""
import importlib.util,json,os,time
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('fl',os.path.join(HERE,'face_lib.py')); fl=importlib.util.module_from_spec(spec); spec.loader.exec_module(fl)
def main():
 t0=time.time(); A=fl.build_A(); b=fl.M*np.ones(A.shape[0]); print('A',A.shape,A.nnz,'built',round(time.time()-t0,2),flush=True)
 out={'A_shape':list(A.shape),'nnz':int(A.nnz),'m':fl.M,'attempts':[]}
 rng=np.random.default_rng(20261241)
 for trial,kind in enumerate(['gaussian','sparse']):
  if kind=='gaussian': c=rng.standard_normal(fl.N)
  else: c=np.zeros(fl.N); idx=rng.choice(fl.N,size=1000,replace=False); c[idx]=rng.standard_normal(1000)
  t=time.time(); print('solving',trial,kind,flush=True)
  res=linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method='highs',options={'time_limit':90,'presolve':True,'disp':False})
  dt=round(time.time()-t,2); rec={'trial':trial,'kind':kind,'status':int(res.status),'message':str(res.message),'success':bool(res.success),'seconds':dt}
  print('RESULT',rec,flush=True)
  if res.success:
   p=np.maximum(res.x,0); supp=np.where(p>1e-10)[0]; rec['support_gt1e-10']=int(len(supp)); rec['minp']=float(p.min()); rec['sum']=float(p.sum()); rec['face_residual']=float(np.max(np.abs(A@p-b))); rec['obj']=float(res.fun)
   fn=f'vertex_{trial}_{kind}.npy'; np.save(os.path.join(OUT,fn),p); rec['p_file']=fn; rec['support_indices_file']=fn
   te=time.time(); ev=fl.eval_p6(p); rec['eval']=ev; rec['eval_seconds']=round(time.time()-te,2); print('EVAL',kind,'supp',len(supp),'R2',ev['R2'],'Rphi',ev['R_phi'],'RJ',ev['R_J'],'Rfull',ev['R_full'],'t',rec['eval_seconds'],flush=True)
  out['attempts'].append(rec); json.dump(out,open(os.path.join(OUT,'02_lp_vertices.json'),'w'),indent=1)
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'02_lp_vertices.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
