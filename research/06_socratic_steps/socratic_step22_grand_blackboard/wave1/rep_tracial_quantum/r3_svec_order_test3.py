
import numpy as np, scipy.sparse as sp, clarabel
def svec(C):
    m=C.shape[0]; out=[]
    for j in range(m):
        for i in range(j+1): out.append(C[i,j]*(1.0 if i==j else np.sqrt(2.0)))
    return np.array(out)
rng=np.random.default_rng(0)
for m in [4,11]:
    for t in range(6):
        v=rng.normal(size=m); C=np.outer(v,v)+(np.eye(m)*0.1 if t%2 else 0)
        b=svec(C); A=sp.csc_matrix((len(b),1)); q=np.zeros(1)
        sol=clarabel.DefaultSolver(sp.csc_matrix((1,1)),q,A,b,[clarabel.PSDTriangleConeT(m)],clarabel.DefaultSettings()).solve()
        print(m,t,str(sol.status), 'obj',sol.obj_val, 'resnorm', sol.resid if hasattr(sol,'resid') else '-')
