"""03_validate_Rphi_best.py -- validate Phase29 D141 witness rank/hitting/D and exact-DP best Rphi order."""
import importlib.util,itertools,json,os
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1
K=np.array([[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]],dtype=int)
def rank_mod(M):
 M=np.array(M,dtype=int)%7; rows,cols=M.shape; r=0
 for c in range(cols):
  piv=next((i for i in range(r,rows) if M[i,c]%7),None)
  if piv is None: continue
  M[[r,piv]]=M[[piv,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=M[r]*inv%7
  for i in range(rows):
   if i!=r and M[i,c]%7:
    f=M[i,c]%7; M[i]=(M[i]-f*M[r])%7
  r+=1
 return r
def main():
 co=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int8); Kv=(co.astype(np.int16)@K)%7; bad=int(np.sum((~np.all(Kv==0,axis=1))&(~np.any((Kv==3)|(Kv==4),axis=1))))
 D12all=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); D=D12all[np.all((D12all.astype(np.int16)@K.T)%7==0,axis=1)]; wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); order=[0,1,8,4,5,2,3,6,7,9,10,11]
 stb=p36.stats(D,w,range(12),12); sto=p36.stats(D,w,order,12)
 out={'K':K.tolist(),'rank':rank_mod(K),'hitting_bad':bad,'D_size':len(D),'Z':float(w.sum()),'baseline':stb,'best_order':order,'best_stats':sto,'below_n9_Rphi':bool(sto['R_phi']<0.429682791149131),'below_zero_Rphi':bool(sto['R_phi']<=0)}
 print('D',len(D),'rank',out['rank'],'bad',bad,'baseline Rphi',stb['R_phi'],'best Rphi',sto['R_phi'],'order',order,'R2',sto['R2'],'below_n9',out['below_n9_Rphi'],flush=True)
 json.dump(out,open(os.path.join(OUT,'03_validate_Rphi_best.json'),'w'),indent=1); print('wrote')
if __name__=='__main__': main()
