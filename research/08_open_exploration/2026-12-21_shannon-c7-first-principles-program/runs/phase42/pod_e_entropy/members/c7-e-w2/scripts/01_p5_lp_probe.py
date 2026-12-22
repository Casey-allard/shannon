"""Phase42: P5 sparse LP R^otimes5; verify feasibility; probe random-objective HiGHS vertices."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix,kron
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u)
W=np.zeros((7,7))
for i in range(7): W[i,i]=1; W[i,(i+1)%7]=u; W[i,(i-1)%7]=u
R=np.array(W[:5,:]); rk=np.linalg.matrix_rank(R)
A=csr_matrix(R)
for _ in range(4): A=kron(A,csr_matrix(R),format='csr')
b=np.full(A.shape[0],theta**(-5))
print("R rank",rk,"A",A.shape,"nnz",A.nnz,"MB",(A.data.nbytes+A.indices.nbytes+A.indptr.nbytes)/1e6,flush=True)
# known crystal: K line (1,2,3,0,0), uniform H=Kperp size7^4=2401
line=(1,2,3,0,0); H=[]
for x in itertools.product(range(7),repeat=5):
    if sum(line[i]*x[i] for i in range(5))%7==0: H.append(x)
p=np.zeros(7**5)
for x in H: p[sum(x[i]*7**(4-i) for i in range(5))]=1/len(H)
print("H size",len(H),"Ap-b",np.max(np.abs(A@p-b)),"sum",p.sum(),flush=True)
rng=np.random.default_rng(4242); out={"R_rank":int(rk),"A_shape":list(A.shape),"A_nnz":int(A.nnz),"A_MB":(A.data.nbytes+A.indices.nbytes+A.indptr.nbytes)/1e6,"known_line_H":len(H),"known_res":float(np.max(np.abs(A@p-b))),"known_sum":float(p.sum()),"probes":[]}
for it in range(3):
    c=rng.normal(size=7**5)
    t0=time.time(); res=linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    dt=time.time()-t0
    supp=int(np.sum(res.x>1e-9)) if res.x is not None else None
    resid=float(np.max(np.abs(A@res.x-b))) if res.x is not None else None
    print("probe",it,"status",res.status,res.message,"time",dt,"supp",supp,"resid",resid,"fun",res.fun,flush=True)
    out["probes"].append({"seed":4242+it,"status":int(res.status),"message":res.message,"time_s":dt,"support":supp,"residual":resid,"fun":float(res.fun) if res.fun is not None else None})
    if res.x is not None and supp and supp>0:
        out["last_p"]=res.x.tolist()
(OUT/"01_p5_lp_probe.json").write_text(json.dumps(out,indent=2))
print("DONE",flush=True)
