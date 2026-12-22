"""03_validate_best.py -- validate best from 01_deep_state.json: rank4, hitting2400 bad0,
direct full D12 enumeration, stats; writes 03_validate_best.json."""
import itertools,json,os
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
import importlib.util
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1
D12=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); CO=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int8); CO=CO[np.any(CO!=0,axis=1)]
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
 st=json.load(open(os.path.join(OUT,'01_deep_state.json'))); best=st['best']; K=np.array(best['K'],dtype=int); rank=rank_mod(K); Kv=(CO.astype(np.int16)@K)%7; bad=int(np.sum(~np.any((Kv==3)|(Kv==4),axis=1)))
 mask=np.all((D12.astype(np.int16)@K.T)%7==0,axis=1); D=D12[mask]; wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); stt=p36.stats(D,w,list(range(12)),12)
 out={'source_state':'01_deep_state.json','proposals':st['proposals'],'valid_evaluated':st['valid_evaluated'],'unique_valid':st['unique_valid'],'seconds':st['seconds'],'complete':st.get('complete'),'K12_best':K.tolist(),'order':list(range(12)),'rank_mod7':rank,'hitting_nonzero':len(CO),'hitting_bad':bad,'D_direct_enum':int(len(D)),'R_phi':stt['R_phi'],'R2':stt['R2'],'R_J':stt['R_J'],'R_full':stt['R_full'],'E_a':stt['E_a'],'target':stt['target'],'C_full':stt['C_full'],'EC':stt['EC'],'below_phase61_record':bool(stt['R_phi']<0.5590882802896164-1e-8),'matches_phase61_record':bool(abs(stt['R_phi']-0.5590882802896164)<1e-8)}
 json.dump(out,open(os.path.join(OUT,'03_validate_best.json'),'w'),indent=1); print('validated proposals',st['proposals'],'complete',st.get('complete'),'rank',rank,'bad',bad,'D',len(D),'Rphi',stt['R_phi'],'R2',stt['R2'],'RJ',stt['R_J'],'Rfull',stt['R_full'],'Ea',stt['E_a'],'target',stt['target'],'Cfull',stt['C_full'],'below_phase61',out['below_phase61_record'],flush=True)
if __name__=='__main__': main()
