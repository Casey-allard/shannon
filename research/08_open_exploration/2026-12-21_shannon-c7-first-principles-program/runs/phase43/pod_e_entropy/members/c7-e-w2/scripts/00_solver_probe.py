import time,math,json
import numpy as np
from scipy.sparse import csr_matrix,kron
from scipy.optimize import linprog
try:
 import highspy; print("highspy available",highspy.Highs().version() if hasattr(highspy.Highs(),'version') else 'yes',flush=True)
except Exception as e: print("highspy unavailable",repr(e),flush=True)
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u)
W=np.zeros((7,7))
for i in range(7): W[i,i]=1; W[i,(i+1)%7]=u; W[i,(i-1)%7]=u
R=np.array(W[:5,:]); A=csr_matrix(R)
for _ in range(4): A=kron(A,csr_matrix(R),format='csr')
b=np.full(A.shape[0],theta**(-5))
rng=np.random.default_rng(4343); c=rng.normal(size=7**5)
# sparse objective: only 100 nonzeros random
cs=np.zeros(7**5); idx=rng.choice(7**5,size=100,replace=False); cs[idx]=rng.normal(size=100)
for name,obj in [("gauss",c),("sparse100",cs)]:
 for meth,opts in [("highs-ipm",{"time_limit":25,"presolve":True}),("highs-ds",{"time_limit":25,"presolve":True}),("highs",{"time_limit":25,"presolve":False})]:
  t0=time.time(); 
  try:
   res=linprog(obj,A_eq=A,b_eq=b,bounds=(0,None),method=meth,options=opts)
   supp=int(np.sum(res.x>1e-8)) if res.x is not None else None
   print(name,meth,opts,"status",res.status,res.message[:80],"time",time.time()-t0,"supp",supp,"fun",res.fun,flush=True)
  except Exception as e: print(name,meth,"ERR",repr(e),flush=True)
