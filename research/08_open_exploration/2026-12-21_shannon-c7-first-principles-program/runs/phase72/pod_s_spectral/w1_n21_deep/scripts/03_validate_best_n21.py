"""03_validate_best_n21.py -- validate best among 01_n21_state*.json and save local order check."""
import itertools,json,math,os,importlib.util,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
sp=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(sp); sp.loader.exec_module(p36); U1=p36.U1
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n21_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
CO=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int8); CO=CO[np.any(CO!=0,axis=1)]
def main():
 states=[]
 for fn in ['01_n21_state.json','01_n21_state_b.json','01_n21_state_c.json']:
  p=os.path.join(OUT,fn)
  if os.path.exists(p): states.append((fn,json.load(open(p))))
 fn,st=min(states,key=lambda x:x[1]['best']['R_phi']); best=st['best']; K=np.array(best['K'],dtype=int)%7
 M=K.copy(); rank=0
 for c in range(21):
  piv=next((i for i in range(rank,7) if M[i,c]%7),None)
  if piv is None: continue
  M[[rank,piv]]=M[[piv,rank]]; inv=pow(int(M[rank,c]),-1,7); M[rank]=M[rank]*inv%7
  for i in range(7):
   if i!=rank and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[rank])%7
  rank+=1
 Kv=(CO.astype(np.int16)@K)%7; bad=int(np.sum(~np.any((Kv==3)|(Kv==4),axis=1)))
 D,wt=lib.buildD(K); w=np.array([U1**int(x) for x in wt]); Z=float(w.sum()); stt=p36.stats(D,w,range(21),21)
 out={'source_state':fn,'K21_best':K.tolist(),'order_best_identity':list(range(21)),'rank_mod7':rank,'hitting_nonzero':len(CO),'hitting_bad':bad,'D':int(len(D)),'Z':Z,'R_phi':stt['R_phi'],'R2':stt['R2'],'R_J':stt['R_J'],'R_full':stt['R_full'],'E_a':stt['E_a'],'target':stt['target'],'C_full':stt['C_full'],'EC':stt['EC'],'below_D6207_baseline':bool(stt['R_phi']<0.9726393666136804-1e-9),'baseline':0.9726393666136804,'proposals':st['proposals'],'valid_evaluated':st['valid_evaluated'],'unique_valid':st['unique_valid'],'seconds':st['seconds'],'chain':st.get('chain'),'complete':st.get('complete')}
 json.dump(out,open(os.path.join(OUT,'03_validate_best_n21.json'),'w'),indent=1)
 # local order check on D (all210 single swaps)
 fs=lib.fs; t=time.time(); st0=fs.stats_fast(D,w,21); besto=(st0['R_phi'],None,None)
 for a in range(21):
  for b in range(a+1,21):
   o=list(range(21)); o[a],o[b]=o[b],o[a]; s=fs.stats_fast(D[:,o],w,21)
   if s['R_phi']<besto[0]-1e-15: besto=(s['R_phi'],a,b)
 json.dump({'base_Rphi':st0['R_phi'],'best_single_swap_Rphi':besto[0],'best_swap':[besto[1],besto[2]] if besto[1] is not None else None,'identity_local_optimum':besto[1] is None,'order_best':list(range(21)),'seconds':round(time.time()-t,2)},open(os.path.join(OUT,'01_order_local.json'),'w'),indent=1)
 print('source',fn,'rank',rank,'bad',bad,'D',len(D),'Z',Z,'Rphi',stt['R_phi'],'R2',stt['R2'],'target',stt['target'],'below',out['below_D6207_baseline'],'state chain',st.get('chain'),'props',st['proposals'],'valid',st['valid_evaluated'],'uniq',st['unique_valid'],'sec',st['seconds']); print('order',besto,flush=True)
if __name__=='__main__': main()
