"""02_validate_final_candidate.py -- validate improved n21 variant b K from log; full MITM/hitting/stats."""
import itertools,json,math,os,time,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
sp=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(sp); sp.loader.exec_module(p36); U1=p36.U1
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n21_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
CO=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int8); CO=CO[np.any(CO!=0,axis=1)]
# independent split11+10 full MITM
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
 K=np.array([[1,0,0,0,0,0,0,1,0,0,0,0,0,2,1,5,0,0,0,3,4],[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],[0,0,1,0,0,0,0,0,0,0,0,3,0,5,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,0,3,2,6,3,0,0,6,0,3,0,6,0,0],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],[0,0,0,0,0,1,0,0,2,0,4,2,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,0,5,0,0,0,3,0,0]],dtype=int)
 t0=time.time(); M=K.copy(); rank=0
 for c in range(21):
  piv=next((i for i in range(rank,7) if M[i,c]%7),None)
  if piv is None: continue
  M[[rank,piv]]=M[[piv,rank]]; inv=pow(int(M[rank,c]),-1,7); M[rank]=M[rank]*inv%7
  for i in range(7):
   if i!=rank and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[rank])%7
  rank+=1
 t=time.time(); bad=lib.hit_bad(K,True); th=round(time.time()-t,2); print('full hitting bad',bad,'sec',th,flush=True)
 t=time.time(); D,wt=lib.buildD(K); w=np.array([U1**int(x) for x in wt]); Z=float(w.sum()); st=p36.stats(D,w,range(21),21); tb=round(time.time()-t,2)
 D2,wt2=build1110(K); Z2=float(np.sum(np.array([U1**int(x) for x in wt2]))); print('D10+11',len(D),'D11+10',len(D2),'Z',Z,Z2,'statssec',tb,flush=True)
 out={'provenance':'Phase74 variant b chain0 step155 IMPROVED; K from anneal_n21_b.log','K21_rows':K.tolist(),'order':list(range(21)),'rank_mod7':rank,'hitting_nonzero':len(CO),'hitting_bad':bad,'D_MITM_10_11':int(len(D)),'D_MITM_11_10':int(len(D2)),'D_match':int(len(D))==int(len(D2)),'Z':Z,'Z_11_10':Z2,'R_phi':st['R_phi'],'R2':st['R2'],'R_J':st['R_J'],'R_full':st['R_full'],'E_a':st['E_a'],'target':st['target'],'C_full':st['C_full'],'EC':st['EC'],'baseline_D7317_ordered':0.967705039632162,'improvement_vs_baseline':0.967705039632162-st['R_phi'],'log_raw_Rphi':0.9644766238692446,'log_raw_R2':0.6224871091427246,'below_baseline':bool(st['R_phi']<0.967705039632162-1e-9),'seconds':round(time.time()-t0,2)}
 json.dump(out,open(os.path.join(OUT,'final_candidate_validation.json'),'w'),indent=1); json.dump(out,open(os.path.join(OUT,'final_candidate.json'),'w'),indent=1)
 print('rank',rank,'bad',bad,'D',len(D),out['D_match'],'Z',Z,'Rphi',st['R_phi'],'R2',st['R2'],'RJ',st['R_J'],'Rfull',st['R_full'],'Ea',st['E_a'],'target',st['target'],'Cfull',st['C_full'],'improve',out['improvement_vs_baseline'],'sec',out['seconds'],flush=True)
if __name__=='__main__': main()
