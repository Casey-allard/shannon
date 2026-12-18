import numpy as np, math, time
from scipy.spatial import ConvexHull
from scipy.optimize import linprog
from arith_common import *
from q_lp_general import setup, rhs_for, sigma2, sigma4

e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
def build_hull(M):
    T=np.loadtxt(f"/tmp/triples_{M}.txt",dtype=np.int64)
    V=np.unique(T[:,0:3],axis=0).astype(float)
    print("M",M,"T",T.shape,"unique block1",V.shape[0],flush=True)
    t0=time.time(); h=ConvexHull(V); print(" hull facets",len(h.equations),"time",round(time.time()-t0,1),flush=True)
    return h.equations, V

def convlp(M, tlim=300):
    eq,V=build_hull(M)
    NR,nD,Aeq,sym=setup(3); NV=NR*9; NS=NR*3
    beq=rhs_for(3,nD,M)
    # variables 9 per orbit (513) plus none
    # box: coordinates bounded by [-2M^2, 2M^2]
    # assemble A_ub: hull facets for each orbit + others
    nf=eq.shape[0]
    # We will build sparse matrices via scipy.sparse
    from scipy.sparse import lil_matrix, csr_matrix, vstack as spvstack
    nrow = nf*NR + Aeq.shape[0] + sym.shape[0]
    Aub=lil_matrix((nf*NR, NV))
    bub=np.zeros(nf*NR)
    for i in range(NR):
        for k in range(nf):
            row=nf*i+k
            Aub[row,9*i:9*i+3]=eq[k,0:3]
            bub[row]=-eq[k,3]
    Aeqall=spvstack([csr_matrix(Aeq), csr_matrix(sym)])
    beqall=np.concatenate([beq, np.zeros(sym.shape[0])])
    Aall=spvstack([csr_matrix(Aub), Aeqall])
    ball=np.concatenate([bub, beqall])
    lb=np.r_[np.full(NV,-2.0*M*M)]; ub=np.r_[np.full(NV,2.0*M*M)]
    t0=time.time()
    res=linprog(np.zeros(NV), A_ub=None, b_ub=None, A_eq=None, b_eq=None, bounds=list(zip(lb,ub)), method="highs")
    # use scipy.optimize.milp-like general constraints: use linprog with A_ub/A_eq separately
    res=linprog(np.zeros(NV), A_ub=csr_matrix(Aub), b_ub=bub, A_eq=Aeqall, b_eq=beqall, bounds=list(zip(lb,ub)), method="highs")
    print("M",M,"convT LP status",res.status,res.message[:60],"time",round(time.time()-t0,1),flush=True)
    return res

if __name__=="__main__":
    import sys
    for M in [int(x) for x in sys.argv[1:]] or [36,35,34]:
        convlp(M)