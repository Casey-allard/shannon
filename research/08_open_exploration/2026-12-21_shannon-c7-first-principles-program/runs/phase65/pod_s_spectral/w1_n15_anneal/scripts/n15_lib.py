"""n15_lib.py -- n15 rank5 hitting subspace evaluator: RREF, hitting16806, split7+8 D-builder, vectorized stats."""
import itertools,os,importlib.util,math
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('fs',os.path.join(HERE,'fast_stats_m3.py')); fs=importlib.util.module_from_spec(spec); spec.loader.exec_module(fs); U1=fs.U1
D7=np.array(list(itertools.product([0,1,6],repeat=7)),dtype=np.int8); D8=np.array(list(itertools.product([0,1,6],repeat=8)),dtype=np.int8); W7=np.sum(D7!=0,axis=1); W8=np.sum(D8!=0,axis=1); POW5=(7**np.arange(5,dtype=np.int32))
CO=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int8); CO=CO[np.any(CO!=0,axis=1)]
def rref(K):
 M=np.array(K,dtype=np.int64)%7; r=0
 for c in range(15):
  piv=None
  for i in range(r,5):
   if M[i,c]%7: piv=i; break
  if piv is None: continue
  if piv!=r: M[[r,piv]]=M[[piv,r]]
  inv=pow(int(M[r,c]),-1,7); M[r]=M[r]*inv%7
  for i in range(5):
   if i!=r and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[r])%7
  r+=1
  if r==5: break
 return M if r==5 else None
def hit_bad(K):
 Kv=(CO.astype(np.int16)@K)%7; return int(np.sum(~np.any((Kv==3)|(Kv==4),axis=1)))
def buildD(K):
 K1=K[:,:7]; K2=K[:,7:]
 synL=(D7.astype(np.int16)@K1.T)%7; synR=(D8.astype(np.int16)@K2.T)%7
 cL=(synL.astype(np.int32)*POW5).sum(axis=1); cR=(((-synR)%7).astype(np.int32)*POW5).sum(axis=1)
 orderL=np.argsort(cL,kind='stable'); orderR=np.argsort(cR,kind='stable'); cl=cL[orderL]; cr=cR[orderR]; i=j=0; parts=[]
 while i<len(cl) and j<len(cr):
  if cl[i]<cr[j]: i+=1; continue
  if cl[i]>cr[j]: j+=1; continue
  v=cl[i]; ii=i
  while i<len(cl) and cl[i]==v: i+=1
  jj=j
  while j<len(cr) and cr[j]==v: j+=1
  iL=orderL[ii:i]; iR=orderR[jj:j]; A=D7[iL]; B=D8[iR]; nb=len(B); parts.append((np.hstack([np.repeat(A,nb,axis=0),np.tile(B,(len(A),1))]),np.repeat(W7[iL],nb)+np.tile(W8[iR],len(A))))
 if not parts: return np.zeros((0,15),dtype=np.int8),np.zeros(0,dtype=int)
 return np.vstack([p[0] for p in parts]),np.concatenate([p[1] for p in parts])
_cached={}
def evaluate(K):
 K=np.array(K,dtype=np.int64)%7; R=rref(K)
 if R is None: return None,{'reason':'rank<5'}
 key=R.astype(np.uint8).tobytes()
 if key in _cached: return _cached[key],{'cached':True}
 bad=hit_bad(R)
 if bad>0: return None,{'reason':'not_hitting','bad':bad}
 D,wt=buildD(R); w=np.array([U1**int(x) for x in wt]); st=fs.stats_fast(D,w,15)
 rec={'K':R.tolist(),'D':int(len(D)),'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E_a':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'hit_bad':bad,'Z':float(w.sum())}
 _cached[key]=rec; return rec,{'cached':False}
