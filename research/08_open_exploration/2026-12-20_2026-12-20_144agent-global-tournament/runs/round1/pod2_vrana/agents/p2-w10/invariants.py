import sys, json, time
sys.path.insert(0, '../../shared')
import numpy as np
import graphlib as gl
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

G = gl.gate_graphs()
def alpha_milp(A):
    n=A.shape[0]
    c=-np.ones(n)
    A_ub=lil_matrix((0,n)); b_ub=[]
    # constraints x_i+x_j<=1 for edges
    edges=np.argwhere(np.triu(A,1))
    M=lil_matrix((len(edges),n))
    for r,(i,j) in enumerate(edges):
        M[r,i]=1; M[r,j]=1
    res=milp(c, integrality=np.ones(n), bounds=Bounds(0,1), constraints=LinearConstraint(M.tocsr(), -np.inf*np.ones(len(edges)), np.ones(len(edges))))
    return int(round(-res.fun))

out={}
for name,A in G.items():
    t=time.time(); a=alpha_milp(A); dt=time.time()-t
    out[name]={"n":int(A.shape[0]),"alpha":a,"alpha_over_n":a/A.shape[0],"edges":int(A.sum()//2)}
    print(name, out[name], f"{dt:.2f}s", flush=True)
json.dump(out, open('invariants.json','w'), indent=2)
