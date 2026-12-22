"""03_validate_best_n15.py -- pick best across n15 states, validate rank5/hitting16806/direct split D/p36 stats; save witness."""
import itertools,json,math,os,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
sp=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(sp); sp.loader.exec_module(p36); U1=p36.U1
D7=np.array(list(itertools.product([0,1,6],repeat=7)),dtype=np.int8); D8=np.array(list(itertools.product([0,1,6],repeat=8)),dtype=np.int8); W7=np.sum(D7!=0,axis=1); W8=np.sum(D8!=0,axis=1); POW5=(7**np.arange(5,dtype=np.int32)); CO=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int8); CO=CO[np.any(CO!=0,axis=1)]
def buildD(K):
 K1=K[:,:7];K2=K[:,7:]; synL=(D7.astype(np.int16)@K1.T)%7; synR=(D8.astype(np.int16)@K2.T)%7; cL=(synL.astype(np.int32)*POW5).sum(axis=1); cR=(((-synR)%7).astype(np.int32)*POW5).sum(axis=1); oL=np.argsort(cL,kind='stable'); oR=np.argsort(cR,kind='stable'); cl=cL[oL]; cr=cR[oR]; i=j=0; parts=[]
 while i<len(cl) and j<len(cr):
  if cl[i]<cr[j]: i+=1;continue
  if cl[i]>cr[j]: j+=1;continue
  v=cl[i]; ii=i
  while i<len(cl) and cl[i]==v: i+=1
  jj=j
  while j<len(cr) and cr[j]==v: j+=1
  iL=oL[ii:i];iR=oR[jj:j]; A=D7[iL];B=D8[iR]; nb=len(B); parts.append((np.hstack([np.repeat(A,nb,axis=0),np.tile(B,(len(A),1))]),np.repeat(W7[iL],nb)+np.tile(W8[iR],len(A))))
 return np.vstack([p[0] for p in parts]),np.concatenate([p[1] for p in parts])
def main():
 states=[]
 for fn in ['01_n15_state.json','01_n15_state_b.json','01_n15_state_c.json']:
  p=os.path.join(OUT,fn)
  if os.path.exists(p):
   d=json.load(open(p)); states.append((fn,d))
 fn,st=min(states,key=lambda x:x[1]['best']['R_phi']); best=st['best']; K=np.array(best['K'],dtype=int)%7
 M=K.copy(); rank=0
 for c in range(15):
  piv=next((i for i in range(rank,5) if M[i,c]%7),None)
  if piv is None: continue
  M[[rank,piv]]=M[[piv,rank]]; inv=pow(int(M[rank,c]),-1,7); M[rank]=M[rank]*inv%7
  for i in range(5):
   if i!=rank and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[rank])%7
  rank+=1
 Kv=(CO.astype(np.int16)@K)%7; bad=int(np.sum(~np.any((Kv==3)|(Kv==4),axis=1)))
 D,wt=buildD(K); w=np.array([U1**int(x) for x in wt]); Z=float(w.sum()); stt=p36.stats(D,w,range(15),15)
 out={'source_state':fn,'K15_best':K.tolist(),'order':list(range(15)),'rank_mod7':rank,'hitting_nonzero':len(CO),'hitting_bad':bad,'D_split_7_8':int(len(D)),'Z':Z,'R_phi':stt['R_phi'],'R2':stt['R2'],'R_J':stt['R_J'],'R_full':stt['R_full'],'E_a':stt['E_a'],'target':stt['target'],'C_full':stt['C_full'],'EC':stt['EC'],'below_baseline':bool(stt['R_phi']<0.7115789432432673-1e-9),'baseline':0.7115789432432673,'proposals':st['proposals'],'valid_evaluated':st['valid_evaluated'],'unique_valid':st['unique_valid'],'seconds':st['seconds']}
 json.dump(out,open(os.path.join(OUT,'03_validate_best_n15.json'),'w'),indent=1); print('source',fn,'rank',rank,'bad',bad,'D',len(D),'Z',Z,'Rphi',stt['R_phi'],'R2',stt['R2'],'RJ',stt['R_J'],'Rfull',stt['R_full'],'Ea',stt['E_a'],'target',stt['target'],'Cfull',stt['C_full'],'below',out['below_baseline'],flush=True)
if __name__=='__main__': main()
