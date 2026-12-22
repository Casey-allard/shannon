"""03_validate_best_n21.py -- validate best in 01_n21_state*.json against current ordered D7633 baseline .9594114929005944; full MITM/hitting."""
import itertools,json,math,os,importlib.util,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
sp=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(sp); sp.loader.exec_module(p36); U1=p36.U1
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n21_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
CO=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int8); CO=CO[np.any(CO!=0,axis=1)]
def build1110(K):
 K=np.array(K,dtype=int)%7; D10=lib.D10;D11=lib.D11;W10=lib.W10;W11=lib.W11;P7=lib.P7
 synL=(D11.astype(np.int16)@K[:,:11].T)%7; synR=(D10.astype(np.int16)@K[:,11:].T)%7; cL=(synL.astype(np.int32)*P7).sum(axis=1); cR=(((-synR)%7).astype(np.int32)*P7).sum(axis=1); oL=np.argsort(cL,kind='stable');oR=np.argsort(cR,kind='stable');cl=cL[oL];cr=cR[oR];i=j=0;parts=[]
 while i<len(cl) and j<len(cr):
  if cl[i]<cr[j]: i+=1;continue
  if cl[i]>cr[j]: j+=1;continue
  v=cl[i];ii=i
  while i<len(cl) and cl[i]==v:i+=1
  jj=j
  while j<len(cr) and cr[j]==v:j+=1
  iL=oL[ii:i];iR=oR[jj:j]; A=D11[iL];B=D10[iR];nb=len(B);parts.append((np.hstack([np.repeat(A,nb,axis=0),np.tile(B,(len(A),1))]),np.repeat(W11[iL],nb)+np.tile(W10[iR],len(A))))
 return np.vstack([p[0] for p in parts]),np.concatenate([p[1] for p in parts])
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
 t=time.time(); bad=lib.hit_bad(K,True); th=round(time.time()-t,2)
 t=time.time(); D,wt=lib.buildD(K); D2,wt2=build1110(K); w=np.array([U1**int(x) for x in wt]); Z=float(w.sum()); stt=p36.stats(D,w,range(21),21); tb=round(time.time()-t,2)
 out={'source_state':fn,'K21_best':K.tolist(),'order':list(range(21)),'rank_mod7':rank,'hitting_nonzero':len(CO),'hitting_bad':bad,'D_MITM10_11':int(len(D)),'D_MITM11_10':int(len(D2)),'D_match':len(D)==len(D2),'Z':Z,'R_phi':stt['R_phi'],'R2':stt['R2'],'R_J':stt['R_J'],'R_full':stt['R_full'],'E_a':stt['E_a'],'target':stt['target'],'C_full':stt['C_full'],'EC':stt['EC'],'below_current_phase77_baseline':bool(stt['R_phi']<0.9594114929005944-1e-9),'baseline':0.9594114929005944,'proposals':st['proposals'],'valid_evaluated':st['valid_evaluated'],'unique_valid':st['unique_valid'],'seconds':st['seconds'],'chain':st.get('chain'),'complete':st.get('complete'),'hitting_seconds':th,'stats_seconds':tb}
 json.dump(out,open(os.path.join(OUT,'03_validate_best_n21.json'),'w'),indent=1); print('source',fn,'rank',rank,'bad',bad,'D',len(D),len(D2),'Z',Z,'Rphi',stt['R_phi'],'R2',stt['R2'],'target',stt['target'],'below',out['below_current_phase77_baseline'],'state chain',st.get('chain'),'props',st['proposals'],'valid',st['valid_evaluated'],'uniq',st['unique_valid'],'sec',st['seconds'],flush=True)
if __name__=='__main__': main()
