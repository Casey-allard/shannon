"""n24_lib.py -- full-kernel MITM split12+12/13+11 for n24 rank8; order-safe vectorized stats; full hitting optional."""
import itertools,math,os,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('fs',os.path.join(HERE,'fast_stats_m3.py')); fs=importlib.util.module_from_spec(spec); spec.loader.exec_module(fs); U1=fs.U1; phi_m3=fs.phi_m3
D12=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); W12=np.sum(D12!=0,axis=1); D13=np.array(list(itertools.product([0,1,6],repeat=13)),dtype=np.int8); W13=np.sum(D13!=0,axis=1); D11=n21=None
# n11 from n21 lib if available
spec2=importlib.util.spec_from_file_location('n21',os.path.join(HERE,'n21_lib.py')); n21=importlib.util.module_from_spec(spec2); spec2.loader.exec_module(n21)
D11=n21.D11; W11=n21.W11; P8=(7**np.arange(8,dtype=np.int32))
def buildD_general(K,left,right,wl,wr):
 K=np.array(K,dtype=np.int64)%7; L=left.shape[1]; synL=(left.astype(np.int16)@K[:,:L].T)%7; synR=(right.astype(np.int16)@K[:,L:].T)%7; cL=(synL.astype(np.int32)*P8).sum(axis=1); cR=(((-synR)%7).astype(np.int32)*P8).sum(axis=1); oL=np.argsort(cL,kind='stable'); oR=np.argsort(cR,kind='stable'); cl=cL[oL]; cr=cR[oR]; i=j=0; parts=[]
 while i<len(cl) and j<len(cr):
  if cl[i]<cr[j]: i+=1;continue
  if cl[i]>cr[j]: j+=1;continue
  v=cl[i];ii=i
  while i<len(cl) and cl[i]==v:i+=1
  jj=j
  while j<len(cr) and cr[j]==v:j+=1
  iL=oL[ii:i];iR=oR[jj:j]; A=left[iL];B=right[iR];nb=len(B); parts.append((np.hstack([np.repeat(A,nb,axis=0),np.tile(B,(len(A),1))]),np.repeat(wl[iL],nb)+np.tile(wr[iR],len(A))))
 if not parts: return np.zeros((0,left.shape[1]+right.shape[1]),dtype=np.int8),np.zeros(0,dtype=int)
 return np.vstack([p[0] for p in parts]),np.concatenate([p[1] for p in parts])
def buildD(K): return buildD_general(K,D12,D12,W12,W12)
def buildD_13_11(K): return buildD_general(K,D13,D11,W13,W11)
def weights_from_wt(wt): return np.array([U1**int(x) for x in wt])
def stats_fast_safe(D,w,n):
 """Exact prefix-group stats with contiguous remapped prefix ids (no base-7 int64 overflow; valid arbitrary n)."""
 D=np.asarray(D); w=np.asarray(w,float); r=w/w.sum(); nd=len(D); Ea=float(np.sum(r*np.sum(D!=0,axis=1))); target=Ea*math.log(1/U1)
 EC=np.empty(n); Eneg=np.empty(n); Ephi=np.empty(n); prefix=np.zeros(nd,dtype=np.int64)
 for i in range(n):
  if i==0: inv=np.zeros(nd,dtype=np.int64); ng=1
  else:
   uq,inv=np.unique(prefix,return_inverse=True); ng=len(uq)
  gm=np.bincount(inv,weights=r,minlength=ng)
  sym=np.bincount(inv*7+D[:,i].astype(np.int64),weights=r,minlength=ng*7).reshape(ng,7)
  C=np.sum(sym*sym,axis=1)/(gm*gm)
  EC[i]=float(np.sum(gm*C)); Eneg[i]=float(np.sum(gm*(-np.log(C)))); Ephi[i]=float(np.sum(gm*phi_m3(C)))
  prefix=inv*7+D[:,i].astype(np.int64)
 Cfull=float(np.sum(r*r)); Rfull=-math.log(Cfull)-target
 return {'E_a':Ea,'target':target,'C_full':Cfull,'R_full':Rfull,'R_J':float(-np.sum(np.log(EC))-target),'R2':float(np.sum(Eneg)-target),'R_phi':float(np.sum(Ephi)-target),'EC':EC.tolist()}
CO8=None
def get_co8():
 global CO8
 if CO8 is None:
  # all F7^8 coefficient rows int16, 5.76M x 8 (~92MB)
  CO8=np.array(list(itertools.product(range(7),repeat=8)),dtype=np.int16)
 return CO8
def hit_bad_full_fast(K,chunk=120000,return_counts=True):
 """Fully vectorized direct all7^8 coefficients hitting check; no sampling, no factor shortcut."""
 K=np.array(K,dtype=np.int64)%7; CO=get_co8(); good=0; total=len(CO); K16=K.astype(np.int16)
 for st in range(0,total,chunk):
  C=CO[st:st+chunk]; Kv=(C@K16)%7; good+=int(np.sum(np.any((Kv==3)|(Kv==4),axis=1)))
 bad=total-good
 return {'rank':int(K.shape[0]),'total_coeff_tuples':total,'good_all':good,'bad_all_incl_zero':bad,'bad_nonzero':bad-1,'hit_all_nonzero':bool(bad-1==0)}
def hit_bad_full(K,chunk=400000):
 K=np.array(K,dtype=np.int64)%7; r=K.shape[0]; n=K.shape[1]; good=0; total=0; zero_included=True
 for tup in itertools.product(range(7),repeat=r-1):
  base=np.array(tup,dtype=np.int8)
  last=np.arange(7,dtype=np.int8)[:,None]; arr=np.hstack([np.tile(base,(7,1)),last])
  Kv=(arr.astype(np.int16)@K)%7; good+=int(np.sum(np.any((Kv==3)|(Kv==4),axis=1))); total+=7
 bad=total-good
 return {'rank':r,'total_coeff_tuples':total,'good_all':good,'bad_all_incl_zero':bad,'bad_nonzero':bad-1,'hit_all_nonzero':bool(bad-1==0)}
