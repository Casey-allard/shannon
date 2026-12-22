"""01_face_setup.py -- build/verify full P6 sparse face A (15625 x117649) and known crystals."""
import json,os,time,importlib.util
import numpy as np
from scipy.sparse import load_npz
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('fl',os.path.join(HERE,'face_lib.py')); fl=importlib.util.module_from_spec(spec); spec.loader.exec_module(fl)
def main():
 t0=time.time(); A=fl.build_A(); print('A built',A.shape,'nnz',A.nnz,'dtype',A.dtype,'sec',round(time.time()-t0,2),flush=True)
 b=fl.M*np.ones(A.shape[0]); p0=np.ones(fl.N)/fl.N
 # verify local rank and A representation
 rankB5=int(np.linalg.matrix_rank(fl.B5)); rankW0=int(np.linalg.matrix_rank(fl.W0))
 # rowspace span check: B5 rows independent, W0 rank5; A rank=5^6 by Kronecker theorem
 out={'A_shape':list(A.shape),'nnz':int(A.nnz),'local_B5_rank':rankB5,'W0_rank':rankW0,'rank_A_theorem':5**6,'rank_A_theorem_note':'B5=W0[:5,:] has rank5=rank(W0); A=B5^{otimes6}; rank tensor product=5^6=15625 exactly; rows independent.','m_theta_minus6':fl.M,'b_norm':float(np.linalg.norm(b)),'uniform_residual_max':float(np.max(np.abs(A@p0-b))),'uniform_sum':float(p0.sum()),'build_seconds':round(time.time()-t0,2),'crystals':{}}
 print('uniform residual',out['uniform_residual_max'],flush=True)
 names=['Kstar_orig','n6_R2min','leadK','Rphi_min_orbit1']
 for nm in names:
  K=fl.known_basis(nm); p,D,idx=fl.crystal_p(K); res=float(np.max(np.abs(A@p-b))); ev=fl.eval_p6(p); rec={'K':K.tolist(),'D_size':int(len(D)),'sum_p':float(p.sum()),'face_residual_max':res,'eval':ev}; out['crystals'][nm]=rec
  print(nm,'D',len(D),'res',res,'R2',ev['R2'],'Rphi',ev['R_phi'],'RJ',ev['R_J'],'Rfull',ev['R_full'],'EC',[round(x,6) for x in ev['EC']],flush=True)
 # save A? metadata + b; A can be rebuilt quickly; optionally save matrix
 out['seconds']=round(time.time()-t0,2)
 with open(os.path.join(OUT,'01_face_setup.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote',out['seconds'])
if __name__=='__main__': main()
