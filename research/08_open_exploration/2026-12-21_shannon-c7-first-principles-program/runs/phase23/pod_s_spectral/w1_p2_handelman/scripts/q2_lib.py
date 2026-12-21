"""n=2 u1 face evaluator for normalized cubic L_C0(p)."""
import math,numpy as np
U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); M=TH**(-2); LINV=math.log(1/U1)
C0=0.404881748688
def build():
 A=np.zeros((7,7))
 for i in range(7): A[i,(i+1)%7]=A[(i+1)%7,i]=1.0
 W0=np.eye(7)+U1*A; W=np.kron(W0,W0); B=np.eye(7)+A
 a2=np.kron(A,B)+np.kron(B,A); K=W*a2
 return W,K,W*W
_W=_K=_V=None
def data():
 global _W,_K,_V
 if _W is None: _W,_K,_V=build()
 return _W,_K,_V
def stats(p):
 p=np.asarray(p,float); W,K,V=data()
 C=float((p@(V@(p*p)))/(M*M)); T=float((LINV/M)*(p@(K@p))); R=-math.log(C)-T
 return {'C_full':C,'target':T,'R_full':R}
def Lval(p,C0=C0):
 W,K,V=data(); p=np.asarray(p,float)
 C=float((p@(V@(p*p)))/(M*M)); T=float((LINV/M)*(p@(K@p)))
 return float(1-math.log(C0)-C/C0-T)
