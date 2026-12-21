import sys, time, math
sys.path.insert(0, '../../shared')
import graphlib as G
import numpy as np
import cvxpy as cp
from scipy.optimize import milp, LinearConstraint, Bounds, linprog

def theta(A):
    n=A.shape[0]
    X=cp.Variable((n,n), symmetric=True)
    edges=G.edge_list(A)
    cons=[X>>0, cp.trace(X)==1]
    if edges:
        r=np.array([i for i,_ in edges]); c=np.array([j for _,j in edges])
        cons.append(X[r,c]==0)
    p=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    p.solve(solver=cp.CLARABEL, verbose=False)
    return float(p.value)

for name in ['C5','C7','Cbar7','C5_sq','C7_sq','C7_x_Cbar7']:
    A=G.gate_graphs()[name]
    t=time.time(); th=theta(A); dt=time.time()-t
    # chi bar f
    if A.shape[0]<=25:
        t2=time.time(); cbf=G.fractional_clique_cover(A); dt2=time.time()-t2
    else:
        cbf=None; dt2=0
    print(name, A.shape[0], 'theta', th, 'time', round(dt,3), 'chibar_f', cbf, 'time', round(dt2,3))
