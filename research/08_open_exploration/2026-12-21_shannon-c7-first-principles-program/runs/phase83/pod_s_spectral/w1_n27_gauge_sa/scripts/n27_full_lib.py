"""n27_full_lib.py -- full-kernel MITM split13+14 D rebuild for arbitrary rank9 9x27 K, no D slicing."""
import itertools,math,os,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('n27',os.path.join(HERE,'n27_lib.py')); n27=importlib.util.module_from_spec(spec); spec.loader.exec_module(n27)
U1=n27.U1; stats_fast_safe=n27.stats_fast_safe
D13=np.array(list(itertools.product([0,1,6],repeat=13)),dtype=np.int8); W13=np.sum(D13!=0,axis=1).astype(np.int16)
D14=np.array(list(itertools.product([0,1,6],repeat=14)),dtype=np.int8); W14=np.sum(D14!=0,axis=1).astype(np.int16)
P9=(7**np.arange(9,dtype=np.int32))
def buildD(K):
 K=np.array(K,dtype=np.int64)%7
 synL=(D13.astype(np.int16)@K[:,:13].T)%7; synR=(D14.astype(np.int16)@K[:,13:].T)%7
 cL=(synL.astype(np.int32)*P9).sum(axis=1); cR=(((-synR)%7).astype(np.int32)*P9).sum(axis=1)
 oL=np.argsort(cL,kind='stable'); oR=np.argsort(cR,kind='stable'); cl=cL[oL]; cr=cR[oR]; i=j=0; parts=[]
 while i<len(cl) and j<len(cr):
  if cl[i]<cr[j]: i+=1;continue
  if cl[i]>cr[j]: j+=1;continue
  v=cl[i];ii=i
  while i<len(cl) and cl[i]==v:i+=1
  jj=j
  while j<len(cr) and cr[j]==v:j+=1
  iL=oL[ii:i];iR=oR[jj:j]; A=D13[iL];B=D14[iR];nb=len(B);parts.append((np.hstack([np.repeat(A,nb,axis=0),np.tile(B,(len(A),1))]),np.repeat(W13[iL],nb)+np.tile(W14[iR],len(A))))
 if not parts: return np.zeros((0,27),dtype=np.int8),np.zeros(0,dtype=np.int16)
 return np.vstack([p[0] for p in parts]),np.concatenate([p[1] for p in parts])
