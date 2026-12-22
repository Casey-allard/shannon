"""Phase41: build sparse P6 face LP via W rowfactor R^otimes6; verify rank/known crystals; probe random HiGHS vertex."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix,kron
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); lam=7/theta
# 1D W 7x7 support d in 0,+-1
W=np.zeros((7,7),dtype=float)
for i in range(7):
    W[i,i]=1.0
    W[i,(i+1)%7]=u; W[i,(i-1)%7]=u
# R = 5 independent rows of W
R=np.array(W[:5,:],dtype=float)
print("R rank",np.linalg.matrix_rank(R),flush=True)
# build A = R^{otimes 6} (5^6 x 7^6)
A=csr_matrix(R)
for _ in range(5): A=kron(A,csr_matrix(R),format='csr')
print("A",A.shape,"nnz",A.nnz,"MB",(A.data.nbytes+A.indices.nbytes+A.indptr.nbytes)/1e6,"buildtime done",flush=True)
b=np.full(A.shape[0],theta**(-6),dtype=float)
# known n6 crystal K* columns/rows: rows basis from phase37
rows_kstar=[[4,4],[2,3],[1,1],[4,1],[3,0],[0,2]]  # columns? wait these are columns; build rows transpose
# Actually phase37 crystals rows rref: need 2 rows length6. Use raw K* rows from phase27: v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2)
Kstar=[[4,2,1,4,3,0],[4,3,1,1,0,2]]
lead=[[1,1,2,4,6,4],[5,3,2,1,5,6]]
def H_states(rows):
    out=[]
    for x in itertools.product(range(7),repeat=6):
        if all(sum(rows[t][i]*x[i] for i in range(6))%7==0 for t in range(2)): out.append(x)
    return out
def p_from_states(states):
    p=np.zeros(7**6,dtype=float)
    for x in states: p[sum(x[i]*7**(5-i) for i in range(6))]=1.0/len(states)
    return p
for nm,rr in [("Kstar",Kstar),("lead",lead)]:
    p=p_from_states(H_states(rr)); r=np.max(np.abs(A@p-b)); print(nm,"Hstates",len(H_states(rr)),"res",r,"sum",p.sum(),flush=True)
# random objective first solve
rng=np.random.default_rng(4141); c=rng.normal(size=7**6)
t0=time.time(); res=linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
print("LP status",res.status,res.message,"time",time.time()-t0,"fun",res.fun,"nnz supp",np.sum(res.x>1e-9) if res.x is not None else None,flush=True)
out={"A_shape":list(A.shape),"A_nnz":int(A.nnz),"R_rank":int(np.linalg.matrix_rank(R)),"b_value":float(theta**(-6)),"probe":{"status":int(res.status),"message":res.message,"fun":res.fun,"support":int(np.sum(res.x>1e-9)) if res.x is not None else None,"time":time.time()-t0}}
(OUT/"01_p6_lp_probe.json").write_text(json.dumps(out,indent=2))
