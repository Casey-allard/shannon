import numpy as np, math, time
from scipy.spatial import ConvexHull
from scipy.optimize import linprog
from scipy.sparse import lil_matrix, csr_matrix, vstack as spvstack
from arith_common import *
from q_lp_general import setup, rhs_for
e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
def solve(M):
    T=np.loadtxt(f"/tmp/triples_{M}.txt",dtype=np.int64)
    V=np.unique(T[:,0:3],axis=0).astype(float)
    h=ConvexHull(V); eq=h.equations; nf=eq.shape[0]
    NR,nD,Aeq,sym=setup(3); NV=NR*9
    beq=rhs_for(3,nD,M)
    Aub=lil_matrix((nf*NR, NV)); bub=np.zeros(nf*NR)
    for i in range(NR):
        for k in range(nf):
            row=nf*i+k; Aub[row,9*i:9*i+3]=eq[k,0:3]; bub[row]=-eq[k,3]
    Aeqall=spvstack([csr_matrix(Aeq), csr_matrix(sym)])
    beqall=np.concatenate([beq, np.zeros(sym.shape[0])])
    bounds=list(zip(np.full(NV,-2.0*M*M), np.full(NV,2.0*M*M)))
    # objective: pick random direction to get a vertex; or maximize sum X etc
    rng=np.random.default_rng(0)
    for trial in range(3):
        c=rng.normal(size=NV)
        res=linprog(c, A_ub=csr_matrix(Aub), b_ub=bub, A_eq=Aeqall, b_eq=beqall, bounds=bounds, method="highs")
        X=res.x.reshape(NR,9)
        # check block1 membership in T: closest distance
        from scipy.spatial import cKDTree
        tree=cKDTree(V)
        d,idx=tree.query(X[:,0:3])
        print("M",M,"trial",trial,"status",res.status,"max dist to vertex",d.max(),"num exact",(d<1e-6).sum(),"of",NR,flush=True)
        if d.max()<1e-6:
            print("  FOUND INTEGER PROFILE at M",M)
            np.save(f"/tmp/n3_conv_int_M{M}.npy", X); return res
        # print distribution of distances
        print("  d percentiles",np.round(np.percentile(d,[50,90,99,100]),4))
    return res
solve(36)
solve(35)