"""fast_stats_m3.py -- vectorized n21 D-trie stats; phi on [1/3,1] attained by supports m<=3
(validated equal to Phase36 phi7 on dense grid). ~2-3x faster phi evaluation."""
import math, numpy as np
U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); LN=math.log(1/U1)
def phi_m3(C):
 C=np.asarray(C,float); C=np.minimum(1.0,np.maximum(1.0/3.0,C)); best=np.full_like(C,np.inf)
 for m in (2,3):
  for k in range(1,m):
   pp=k/m; var=C/m-1.0/(m*m); ok=var>=-1e-13
   d=np.sqrt(np.maximum(var,0.0)/(pp*(1-pp))); b=1/m+(1-pp)*d; a=1/m-pp*d; ok &= (a>=-1e-11)&(b>=-1e-11)
   bb=np.maximum(b,0.0); aa=np.maximum(a,0.0)
   H=np.where(bb>0,-k*bb*np.log(np.where(bb>0,bb,1.0)),0.0)+np.where(aa>0,-(m-k)*aa*np.log(np.where(aa>0,aa,1.0)),0.0)
   best=np.where(ok,np.minimum(best,H),best)
 best=np.where(C>=1.0-1e-14,0.0,best); best=np.where(C<=1.0/3.0+1e-14,math.log(3),best)
 return best
def stats_fast(D,w,n):
 D=np.asarray(D); w=np.asarray(w,float); r=w/w.sum(); nd=len(D); Ea=float(np.sum(r*np.sum(D!=0,axis=1))); target=Ea*LN
 EC=np.empty(n); Eneg=np.empty(n); Ephi=np.empty(n); prefix=np.zeros(nd,dtype=np.int64)
 for i in range(n):
  if i==0: inv=np.zeros(nd,dtype=np.int64); ng=1
  else:
   uq,inv=np.unique(prefix,return_inverse=True); ng=len(uq)
  gm=np.bincount(inv,weights=r,minlength=ng)
  sym=np.bincount(inv*7+D[:,i].astype(np.int64),weights=r,minlength=ng*7).reshape(ng,7)
  C=np.sum(sym*sym,axis=1)/(gm*gm)
  EC[i]=float(np.sum(gm*C)); Eneg[i]=float(np.sum(gm*(-np.log(C)))); Ephi[i]=float(np.sum(gm*phi_m3(C)))
  prefix=prefix*7+D[:,i]
 Cfull=float(np.sum(r*r)); Rfull=-math.log(Cfull)-target
 return {'E_a':Ea,'target':target,'C_full':Cfull,'R_full':Rfull,'R_J':float(-np.sum(np.log(EC))-target),'R2':float(np.sum(Eneg)-target),'R_phi':float(np.sum(Ephi)-target),'EC':EC.tolist()}
