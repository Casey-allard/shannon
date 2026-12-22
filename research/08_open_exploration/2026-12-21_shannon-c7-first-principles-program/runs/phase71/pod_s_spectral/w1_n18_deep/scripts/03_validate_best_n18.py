"""03_validate_best_n18.py -- validate best in 01_n18_state_main.json vs current n18 D2069 record."""
import itertools,json,math,os,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
sp=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(sp); sp.loader.exec_module(p36); U1=p36.U1
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n18_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
CO=lib.CO
def main():
 st=json.load(open(os.path.join(OUT,'01_n18_state_main.json'))); best=st['best']; K=np.array(best['K'],dtype=int)%7
 # rank
 M=K.copy(); rank=0
 for c in range(18):
  piv=next((i for i in range(rank,6) if M[i,c]%7),None)
  if piv is None: continue
  M[[rank,piv]]=M[[piv,rank]]; inv=pow(int(M[rank,c]),-1,7); M[rank]=M[rank]*inv%7
  for i in range(6):
   if i!=rank and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[rank])%7
  rank+=1
 Kv=(CO.astype(np.int16)@K)%7; bad=int(np.sum(~np.any((Kv==3)|(Kv==4),axis=1)))
 D,wt=lib.buildD(K); w=np.array([U1**int(x) for x in wt]); Z=float(w.sum()); stt=p36.stats(D,w,range(18),18)
 out={'source_state':'01_n18_state_main.json','K18_best':K.tolist(),'order':list(range(18)),'rank_mod7':rank,'hitting_nonzero':len(CO),'hitting_bad':bad,'D':int(len(D)),'Z':Z,'R_phi':stt['R_phi'],'R2':stt['R2'],'R_J':stt['R_J'],'R_full':stt['R_full'],'E_a':stt['E_a'],'target':stt['target'],'C_full':stt['C_full'],'EC':stt['EC'],'below_D2069_baseline':bool(stt['R_phi']<0.8201487036600299-1e-9),'baseline':0.8201487036600299,'proposals':st['proposals'],'valid_evaluated':st['valid_evaluated'],'unique_valid':st['unique_valid'],'seconds':st['seconds'],'chain':st.get('chain'),'complete':st.get('complete')}
 json.dump(out,open(os.path.join(OUT,'03_validate_best_n18.json'),'w'),indent=1); print('rank',rank,'bad',bad,'D',len(D),'Z',Z,'Rphi',stt['R_phi'],'R2',stt['R2'],'target',stt['target'],'below',out['below_D2069_baseline'],'state chain',st.get('chain'),'props',st['proposals'],'valid',st['valid_evaluated'],'uniq',st['unique_valid'],'sec',st['seconds'])
if __name__=='__main__': main()
