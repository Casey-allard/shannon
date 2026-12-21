"""01_search_surplus.py -- arbitrary-p R_J and slicing surplus
D(p)=R_J(p)-sum_a w_a R_J(p_a), n=2,3. Read definitions from Phase25 Pod E w2.
"""
import itertools,json,math,os,time,sys
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P=7; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); LN=math.log(1/U1); M=TH**(-2)
def build(n):
 A=np.zeros((7,7))
 for i in range(7): A[i,(i+1)%7]=A[(i+1)%7,i]=1.0
 W0=np.eye(7)+U1*A; W=np.array([[1.0]])
 for _ in range(n): W=np.kron(W,W0)
 # adjacency count matrix an(x,y)=# coords adjacent, allowed equal/adjacent
 B=np.eye(7)+A; an=np.zeros((7,7))
 for i in range(7): pass
 if n==1: an=A
 elif n==2: an=np.kron(A,B)+np.kron(B,A)
 elif n==3: an=np.kron(np.kron(A,B),B)+np.kron(np.kron(B,A),B)+np.kron(np.kron(B,B),A)
 K=W*an
 return W,K,W0,A,B
_CACHE={}
def data(n):
 if n not in _CACHE: _CACHE[n]=build(n)
 return _CACHE[n]
def ev(p,n):
 p=np.asarray(p,float); W,K,W0,A,B=data(n); m=float(p@(W@p)); N=7**n
 # arrays A_i[x, pre, yi]
 if n==1:
  A0=np.empty((7,1,7))
  for x in range(7): A0[x,0,:]=W0[x]*p
  As=[A0]; prects=[1]
 elif n==2:
  Pmat=p.reshape(7,7); A0=np.empty((49,1,7)); A1=np.empty((49,7,7))
  for x in range(49):
   x0=x//7; x1=x%7; w0=W0[x0]; w1=W0[x1]
   A0[x,0,:]=w0*np.einsum('ab,b->a',Pmat,w1)
   A1[x,:,:]=np.outer(w0,w1)*Pmat
  As=[A0,A1]; prects=[1,7]
 elif n==3:
  Pmat=p.reshape(7,7,7); A0=np.empty((343,1,7)); A1=np.empty((343,7,7)); A2=np.empty((343,49,7))
  for x in range(343):
   x0=x//49; x1=(x//7)%7; x2=x%7; w0=W0[x0]; w1=W0[x1]; w2=W0[x2]
   A0[x,0,:]=w0*np.einsum('abc,b,c->a',Pmat,w1,w2)
   A1[x,:,:]=np.outer(w0,w1)*np.einsum('abc,c->ab',Pmat,w2)
   A2[x,:,:]=(W[x].reshape(7,7,7)*Pmat).reshape(49,7)
  As=[A0,A1,A2]; prects=[1,7,49]
 EC=[]; rs=As[0].sum(axis=2)[:,0]; goodrs=rs>1e-300; rsafe=np.where(goodrs,rs,1.0)
 for A in As:
  Z=A.sum(axis=2); good=Z>1e-300; Zs=np.where(good,Z,1.0); r=A/Zs[:,:,None]; C=(r*r).sum(axis=2)
  w=p[:,None]/rsafe[:,None]
  ec=float(np.sum(np.where(good,w*Z*C,0.0))); EC.append(ec)
 target=float((LN/m)*(p@(K@p)))
 if any(x<=0 for x in EC): return {'valid':False,'m':m,'EC':EC,'target':target}
 RJ=float(-sum(math.log(x) for x in EC)-target)
 return {'valid':True,'m':m,'EC':EC,'target':target,'R_J':RJ}
def surplus(p,n):
 r=ev(p,n)
 if not r['valid']: return None
 p=np.asarray(p,float).reshape([7]*n); w=p.reshape(7,7**(n-1)).sum(axis=1); sl=0.0
 for a in range(7):
  if w[a]<=1e-15: continue
  pa=p[a].reshape(-1)/w[a]; rr=ev(pa,n-1)
  if not rr['valid']: return None
  sl+=float(w[a])*rr['R_J']
 return {'R_J':r['R_J'],'slice_sum':sl,'D':r['R_J']-sl,'EC':r['EC']}
