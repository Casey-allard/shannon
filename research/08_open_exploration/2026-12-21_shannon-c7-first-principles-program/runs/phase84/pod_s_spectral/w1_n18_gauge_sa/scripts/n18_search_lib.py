"""n18_search_lib.py -- full-kernel MITM9+9 D rebuild arbitrary rank6 K18, full hitting117648, stats."""
import os,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n18_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
rref=lib.rref; hit_bad=lib.hit_bad; buildD=lib.buildD; fs=lib.fs
K18seed=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
def rank_mod7(K):
 M=np.array(K,dtype=np.int64)%7; r=0; m,n=M.shape
 for c in range(n):
  piv=None
  for i in range(r,m):
   if M[i,c]%7: piv=i; break
  if piv is None: continue
  if piv!=r: M[[r,piv]]=M[[piv,r]]
  inv=pow(int(M[r,c]),-1,7); M[r]=M[r]*inv%7
  for i in range(m):
   if i!=r and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[r])%7
  r+=1
  if r==m: break
 return r,M
def eval_full(K):
 K=np.array(K,dtype=np.int64)%7; r,M=rank_mod7(K)
 if r!=6: return None,{'reason':'rank<6','rank':r}
 hb=hit_bad(M); # full all117648 nonzero tuples
 if hb!=0: return None,{'reason':'not_hitting','bad':hb}
 D,wt=buildD(M); w=np.array([fs.U1**int(x) for x in wt]); s=fs.stats_fast(D,w,18)
 return {'K':M.tolist(),'D':int(len(D)),'Z':float(w.sum()),'R_phi':float(s['R_phi']),'R2':float(s['R2']),'R_J':float(s['R_J']),'R_full':float(s['R_full']),'E_a':float(s['E_a']),'target':float(s['target']),'C_full':float(s['C_full']),'EC':s['EC'],'rank':6,'hitting_bad':hb,'D_rebuild_method':'full-kernel MITM9+9 all F7^6 syndromes'},{'rank':r,'sec':0}
