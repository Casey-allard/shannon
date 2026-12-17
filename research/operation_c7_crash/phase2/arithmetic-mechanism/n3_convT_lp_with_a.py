import numpy as np, math, time, itertools
from scipy.spatial import ConvexHull
from scipy.optimize import linprog
from scipy.sparse import lil_matrix, csr_matrix, vstack as spvstack
from arith_common import *
from q_lp_general import setup, rhs_for

e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
reps,Ds,rows,rhs=build_system(3)
NR=len(reps)
all_d=[d for d in itertools.product(range(7),repeat=3) if any(d)]
def cos_coeff(d):
    v=np.zeros(9*NR)
    for i,xi in enumerate(reps):
        for ri,r in enumerate((1,2,4)):
            t=sum(r*xi[j]*d[j] for j in range(3))%7
            ct=math.cos(2*math.pi*t/7)
            v[9*i+3*ri]=ct; v[9*i+3*ri+1]=e1*ct; v[9*i+3*ri+2]=e2*ct
    return v
CV=np.array([cos_coeff(d) for d in all_d])  # 342 x 513

def solve(M, add_a=True, a_lo=True, a_hi=True):
    T=np.loadtxt(f"/tmp/triples_{M}.txt",dtype=np.int64)
    Vv=np.unique(T[:,0:3],axis=0).astype(float)
    h=ConvexHull(Vv); eq=h.equations; nf=eq.shape[0]
    NR,nD,Aeq,sym=setup(3); NV=NR*9
    beq=rhs_for(3,nD,M)
    Aub=lil_matrix((nf*NR, NV)); bub=np.zeros(nf*NR)
    for i in range(NR):
        for k in range(nf):
            row=nf*i+k; Aub[row,9*i:9*i+3]=eq[k,0:3]; bub[row]=-eq[k,3]
    blocks=[Aub]; bbs=[bub]
    if add_a:
        m=len(all_d)
        if a_lo: blocks.append(lil_matrix(-CV)); bbs.append(np.full(m,M*M))
        if a_hi: blocks.append(lil_matrix(CV)); bbs.append(np.full(m,343*M-M*M))
    AA=spvstack([csr_matrix(b) for b in blocks])
    bb=np.concatenate(bbs)
    Aeqall=spvstack([csr_matrix(Aeq), csr_matrix(sym)])
    beqall=np.concatenate([beq, np.zeros(sym.shape[0])])
    bounds=list(zip(np.full(NV,-2.0*M*M), np.full(NV,2.0*M*M)))
    t0=time.time()
    res=linprog(np.zeros(NV), A_ub=AA, b_ub=bb, A_eq=Aeqall, b_eq=beqall, bounds=bounds, method="highs")
    print("M",M,"addle a",add_a,"a_lo",a_lo,"a_hi",a_hi,"->",res.status,res.message[:55],"time",round(time.time()-t0,1),flush=True)
    if res.success:
        av=(M*M+CV@res.x)/(343*M)
        print("   a range", av.min(), av.max(),flush=True)
        np.save(f"/tmp/n3_convT_a_M{M}.npy", res.x)
    return res

for M in (36,35,34):
    solve(M, add_a=True)
    solve(M, add_a=True, a_lo=True, a_hi=False)
    solve(M, add_a=True, a_lo=False, a_hi=True)