"""n9_search_lib.py -- full-kernel MITM split4+5 D rebuild arbitrary rank3 K9, full hitting342, stats."""
import itertools,os,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); spec=importlib.util.spec_from_file_location('fs',os.path.join(HERE,'fast_stats_m3.py')); fs=importlib.util.module_from_spec(spec); spec.loader.exec_module(fs); U1=fs.U1
D4=np.array(list(itertools.product([0,1,6],repeat=4)),dtype=np.int8); W4=np.sum(D4!=0,axis=1).astype(np.int16)
D5=np.array(list(itertools.product([0,1,6],repeat=5)),dtype=np.int8); W5=np.sum(D5!=0,axis=1).astype(np.int16); P3=(7**np.arange(3,dtype=np.int32))
CO=np.array(list(itertools.product(range(7),repeat=3)),dtype=np.int8); CO=CO[np.any(CO!=0,axis=1)]
K9seed=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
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
def hit_bad(K):
 Kv=(CO.astype(np.int16)@K)%7; return int(np.sum(~np.any((Kv==3)|(Kv==4),axis=1)))
def buildD(K):
 K=np.array(K,dtype=np.int64)%7; synL=(D4.astype(np.int16)@K[:,:4].T)%7; synR=(D5.astype(np.int16)@K[:,4:].T)%7; cL=(synL.astype(np.int32)*P3).sum(axis=1); cR=(((-synR)%7).astype(np.int32)*P3).sum(axis=1); oL=np.argsort(cL,kind='stable'); oR=np.argsort(cR,kind='stable'); cl=cL[oL]; cr=cR[oR]; i=j=0; parts=[]
 while i<len(cl) and j<len(cr):
  if cl[i]<cr[j]: i+=1;continue
  if cl[i]>cr[j]: j+=1;continue
  v=cl[i];ii=i
  while i<len(cl) and cl[i]==v:i+=1
  jj=j
  while j<len(cr) and cr[j]==v:j+=1
  iL=oL[ii:i];iR=oR[jj:j]; A=D4[iL];B=D5[iR];nb=len(B); parts.append((np.hstack([np.repeat(A,nb,axis=0),np.tile(B,(len(A),1))]),np.repeat(W4[iL],nb)+np.tile(W5[iR],len(A))))
 if not parts: return np.zeros((0,9),dtype=np.int8),np.zeros(0,dtype=np.int16)
 return np.vstack([p[0] for p in parts]),np.concatenate([p[1] for p in parts])
def eval_full(K):
 K=np.array(K,dtype=np.int64)%7; r,M=rank_mod7(K)
 if r!=3: return None,{'reason':'rank<3','rank':r}
 hb=hit_bad(M)
 if hb!=0: return None,{'reason':'not_hitting','bad':hb}
 D,wt=buildD(M); w=np.array([U1**int(x) for x in wt]); s=fs.stats_fast(D,w,9)
 return {'K':M.tolist(),'D':int(len(D)),'Z':float(w.sum()),'R_phi':float(s['R_phi']),'R2':float(s['R2']),'R_J':float(s['R_J']),'R_full':float(s['R_full']),'E_a':float(s['E_a']),'target':float(s['target']),'C_full':float(s['C_full']),'EC':s['EC'],'rank':3,'hitting_bad':hb,'D_rebuild_method':'full-kernel MITM4+5 all F7^3 syndromes'},{'rank':r}
