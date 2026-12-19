#!/usr/bin/env python3
"""n=3 DNN/Shor lift for R_n=max ||p||^2 on F_n."""
import json,time,sys
from pathlib import Path
import numpy as np, cvxpy as cp
HERE=Path(__file__).resolve().parent; ROOT=HERE.parents[3]
sys.path.insert(0,str(ROOT/'research/08_open_exploration/2026-12-18_u1-renyi2-stability/checks'))
from dnn_lift import basis_V, THETA
OUT=HERE/'f_dnn_n3_results.json'
t=time.time(); Q=basis_V(3); d=Q.shape[1]; print('Vdim',d,flush=True)
G=cp.Variable((d,d),symmetric=True); X=Q@G@Q.T
prob=cp.Problem(cp.Maximize(cp.trace(X)),[G>>0,X>=0,cp.sum(X)==1])
prob.solve(solver='SCS',eps=1e-5,max_iters=20000,verbose=False)
rec={'n':3,'V_dim':d,'DNN_value':float(prob.value),'status':prob.status,'seconds':time.time()-t,'theta_inv3':float(THETA**-3)}
print(rec,flush=True); OUT.write_text(json.dumps(rec,indent=1)+'\n')
