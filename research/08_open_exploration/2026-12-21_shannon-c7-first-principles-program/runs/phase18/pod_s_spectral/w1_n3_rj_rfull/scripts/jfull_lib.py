"""R_J and R_full evaluators on P3 at u1, with analytic gradients.
R_J=sum_i -ln(E C_i) - target; R_full=-ln C_full - target;
C_full=sum_x p_x C_x=(1/m^2) sum_{x,y} p_x p_y^2 W_xy^2.
"""
import math
import numpy as np
P7=7; U1=1.0/(2.0*math.cos(math.pi/7.0)); TH=7.0/(1.0+2.0*U1); M=TH**(-3); LINV=math.log(1.0/U1)
_CACHE=None
def BUILD():
 global _CACHE
 if _CACHE is None:
  A=np.zeros((7,7)); 
  for i in range(7): A[i,(i+1)%7]=A[(i+1)%7,i]=1.0
  W0=np.eye(7)+U1*A; W=np.kron(np.kron(W0,W0),W0); B=np.eye(7)+A
  an=(np.kron(np.kron(A,B),B)+np.kron(np.kron(B,A),B)+np.kron(np.kron(B,B),A)); K=W*an
  _CACHE=(W,K,W0,W*W)
 return _CACHE
def jfull(p,need_grad=True):
 p=np.asarray(p,dtype=float); P=p.reshape(7,7,7); W,K,W0,V=BUILD(); N=343
 A0=np.empty((N,1,7)); A1=np.empty((N,7,7)); A2=np.empty((N,49,7))
 for x in range(N):
  x0=x//49; x1=(x//7)%7; x2=x%7; w0=W0[x0]; w1=W0[x1]; w2=W0[x2]
  A0[x,0,:]=w0*np.einsum('abc,b,c->a',P,w1,w2)
  A1[x,:,:]=np.outer(w0,w1)*np.einsum('abc,c->ab',P,w2)
  A2[x,:,:]=(W[x].reshape(7,7,7)*P).reshape(49,7)
 As=[A0,A1,A2]; prects=[1,7,49]; y0=np.arange(343)//49; y1=(np.arange(343)//7)%7; y2=np.arange(343)%7
 target=float((LINV/M)*(p@(K@p)))
 if need_grad: gt=2.0*(LINV/M)*(K@p)
 else: gt=np.zeros(343)
 grad_EC=[]; ECs=[]; gradRJ=np.zeros(343)
 for i,A in enumerate(As):
  Z=A.sum(axis=2); good=Z>1e-300; Zs=np.where(good,Z,1.0); r=A/Zs[:,:,None]; C=(r*r).sum(axis=2)
  EC=float(np.sum(np.where(good,p[:,None]*Z*C,0.0))/M); ECs.append(EC)
  if need_grad:
   h=C[:,:,None]+2.0*(r-C[:,:,None]); h=np.where(good[:,:,None],h,0.0)
   expl=np.where(good,Z*C,0.0).sum(axis=1)/M
   if i==0: hxy=h[:,0,:][:,y0]
   elif i==1: hxy=h[np.arange(343)[:,None],y0[None,:],y1[None,:]]
   else:
    pre_idx=y0*7+y1; hxy=h[np.arange(343)[:,None],pre_idx[None,:],y2[None,:]]
   imp=((p[:,None]*W*hxy).sum(axis=0))/M
   g=expl+imp; grad_EC.append(g)
 p2=p*p; Vp2=V@p2; Vp=V@p; Cfull=float((p@Vp2)/(M*M))
 RJ=float(-sum(math.log(x) for x in ECs)-target); Rfull=float(-math.log(Cfull)-target)
 out={'R_J':RJ,'R_full':Rfull,'ECs':ECs,'C_full':Cfull,'target':target}
 if need_grad:
  gCfull=((Vp2+2.0*p*Vp)/(M*M)); gRfull=-(1.0/Cfull)*gCfull-gt
  gradRJ=sum(-grad_EC[i]/ECs[i] for i in range(3))-gt
  out['grad_R_J']=gradRJ; out['grad_R_full']=gRfull
 return out
