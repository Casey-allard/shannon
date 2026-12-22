"""01_P4P5_lp.py -- verify P4/P5 face setup, known hitting-line crystals, and first HiGHS random vertices."""
import importlib.util,itertools,json,os,time
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('pl',os.path.join(HERE,'pn_lib.py')); pl=importlib.util.module_from_spec(spec); spec.loader.exec_module(pl)
def main():
 t0=time.time(); out={'n4':{'known_crystals':{},'attempts':[]},'n5':{'known_crystals':{},'attempts':[]}}
 for n in [4,5]:
  N=7**n; t=time.time(); A=pl.build_A(n); b=TH=pl.TH**(-n)*np.ones(A.shape[0]); rs=time.time()-t; p0=np.ones(N)/N; res0=float(np.max(np.abs(A@p0-b)))
  out[f'n{n}']['setup']={'shape':list(A.shape),'nnz':int(A.nnz),'rank_theorem':5**n,'B5_rank':int(np.linalg.matrix_rank(pl.S5)),'build_seconds':round(rs,2),'b_m':float(pl.TH**(-n)),'uniform_residual':res0,'uniform_sum':float(p0.sum())}
  print('n',n,'A',A.shape,'nnz',A.nnz,'build',round(rs,2),'uniform_res',res0,flush=True)
  # known hitting line crystals L=(1,2,3,0,...)
  lines={'L1230':[1,2,3]+[0]*(n-3),'L1240':[1,2,4]+[0]*(n-3)}
  for nm,L in lines.items():
   p=pl.hitting_line_p(L); t=time.time(); res=float(np.max(np.abs(A@p-b))); ev=pl.eval_pn(p,n); out[f'n{n}']['known_crystals'][nm]={'L':L,'sum':float(p.sum()),'face_residual':res,'eval':ev,'eval_seconds':round(time.time()-t,2)}
   print('n',n,nm,'res',res,'R2',ev['R2'],'Rphi',ev['R_phi'],'RJ',ev['R_J'],'Rfull',ev['R_full'],'t',round(time.time()-t,2),flush=True)
  # LP attempts random gaussian and sparse
  rng=np.random.default_rng(20261242+n)
  for trial,kind in enumerate(['gaussian','sparse']):
   if kind=='gaussian': c=rng.standard_normal(N)
   else:
    c=np.zeros(N); idx=rng.choice(N,size=min(200,N),replace=False); c[idx]=rng.standard_normal(len(idx))
   t=time.time(); print('solve n',n,kind,flush=True)
   try:
    reslp=linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method='highs',options={'time_limit':60,'presolve':True,'disp':False})
    dt=round(time.time()-t,2); rec={'trial':trial,'kind':kind,'status':int(reslp.status),'message':str(reslp.message),'success':bool(reslp.success),'seconds':dt}
    print('RESULT',n,rec,flush=True)
    if reslp.success:
     p=np.maximum(reslp.x,0); supp=np.where(p>1e-10)[0]; rec.update({'support_gt1e-10':int(len(supp)),'minp':float(p.min()),'sum':float(p.sum()),'face_residual':float(np.max(np.abs(A@p-b))),'obj':float(reslp.fun)})
     fn=f'vertex_n{n}_{trial}_{kind}.npy'; np.save(os.path.join(OUT,fn),p); rec['p_file']=fn
     te=time.time(); ev=pl.eval_pn(p,n); rec['eval']=ev; rec['eval_seconds']=round(time.time()-te,2); print('EVAL',n,kind,'support',len(supp),'R2',ev['R2'],'Rphi',ev['R_phi'],'RJ',ev['R_J'],'Rfull',ev['R_full'],'eval_t',rec['eval_seconds'],flush=True)
   except Exception as e:
    rec={'trial':trial,'kind':kind,'status':-1,'message':str(e),'success':False,'seconds':round(time.time()-t,2)}; print('EXC',n,rec,flush=True)
   out[f'n{n}']['attempts'].append(rec); json.dump(out,open(os.path.join(OUT,'01_P4P5_lp.json'),'w'),indent=1)
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'01_P4P5_lp.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
