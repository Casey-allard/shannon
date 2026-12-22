"""n27_lib.py -- current n27=n21(D7721)⊕n6(K6min), full complete D set84931, order-safe exact stats."""
import itertools,math,os,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('fs',os.path.join(HERE,'fast_stats_m3.py')); fs=importlib.util.module_from_spec(spec); spec.loader.exec_module(fs); U1=fs.U1; phi_m3=fs.phi_m3
spec2=importlib.util.spec_from_file_location('n21',os.path.join(HERE,'n21_lib.py')); n21=importlib.util.module_from_spec(spec2); spec2.loader.exec_module(n21)
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=int)
K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=int)
K27=np.zeros((9,27),dtype=int); K27[:7,:21]=K21; K27[7:9,21:]=K6
def buildD27_product():
 D21,wt21=n21.buildD(K21); G=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int8); mask=np.all((G.astype(np.int16)@K6.T)%7==0,axis=1); D6=G[mask]; wt6=np.sum(D6!=0,axis=1).astype(int)
 D=np.hstack([np.repeat(D21,len(D6),axis=0),np.tile(D6,(len(D21),1))]); wt=np.repeat(wt21,len(D6)).astype(int)+np.tile(wt6,len(D21)).astype(int); return D,wt
def weights_from_wt(wt): return np.array([U1**int(x) for x in wt])
def stats_fast_safe(D,w,n):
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
