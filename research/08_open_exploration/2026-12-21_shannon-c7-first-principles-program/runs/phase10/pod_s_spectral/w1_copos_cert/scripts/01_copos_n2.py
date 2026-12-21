"""01_copos_n2.py -- n=2 copositive degree-2 multiplier SDP for collision bound.
max -b^T M b  s.t. S+N = -I - A^T M A, S PSD, N>=0, M symmetric.
A is 25x49 real character matrix (constant + cos/sin on B^2 minus {0}), A p=b=e0.
Run pinned python -u -B -W error.
"""
import itertools,math,os,json,time
import numpy as np
import cvxpy as cp
P=7; n=2
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
def build():
 xs=list(itertools.product(range(P),repeat=n)); B=[0,1,2,5,6]; rows=[]
 for xi in itertools.product(B,repeat=n):
  if not any(xi): continue
  first=next(v for v in xi if v!=0)
  if first in (5,6): continue
  ang=[2*math.pi*sum(xi[k]*x[k] for k in range(n))/P for x in xs]
  rows.append([math.cos(a) for a in ang]); rows.append([math.sin(a) for a in ang])
 A=np.vstack([np.ones(len(xs)),np.array(rows)]); b=np.zeros(A.shape[0]); b[0]=1.0
 return xs,A,b
def solve(A,b,solver='CLARABEL',target=None):
 m,N=A.shape
 M=cp.Variable((m,m),symmetric=True); S=cp.Variable((N,N),symmetric=True); Nn=cp.Variable((N,N))
 cons=[S+Nn == -np.eye(N)-A.T@M@A, S>>0, Nn>=0]
 if target is not None: cons.append(-cp.quad_form(b,M)<=target)
 obj=cp.Minimize(-cp.quad_form(b,M))
 prob=cp.Problem(obj,cons); t=time.time()
 try:
  if solver=='SCS': prob.solve(solver='SCS',eps_abs=1e-7,eps_rel=1e-7,max_iters=200000)
  else: prob.solve(solver=solver,verbose=False)
  val=prob.value; st=prob.status
 except Exception as e:
  val=None; st='ERROR:'+str(e)
 return {'solver':solver,'target':target,'status':st,'value':None if val is None else float(val),'seconds':round(time.time()-t,2)}
if __name__=='__main__':
 xs,A,b=build(); print('A shape',A.shape,'rank',np.linalg.matrix_rank(A,tol=1e-8)); 
 out={'A_shape':list(A.shape),'rank':int(np.linalg.matrix_rank(A,tol=1e-8)),'target':7**(-4/3),'theta_inv2':(1/(7/(1+2*(1/(2*math.cos(math.pi/7))))))**2,'runs':[]}
 for solver in ['CLARABEL','SCS']:
  for target in [None,7**(-4/3)]:
   r=solve(A,b,solver,target); out['runs'].append(r); print(r,flush=True)
 # also target slightly above 7^{-4/3} e.g theta^-2
 for target in [out['theta_inv2'],out['theta_inv2']-1e-5]:
  r=solve(A,b,'CLARABEL',target); out['runs'].append(r); print(r,flush=True)
 with open(os.path.join(OUT,'01_copos_n2.json'),'w') as f: json.dump(out,f,indent=1)
 print(out)
