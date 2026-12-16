"""07: closing checks: lambda uniform via dual, p* optimality, window arithmetic, C5 mixed-kernel gate."""
import json, math
import numpy as np
import cvxpy as cp
from scipy.optimize import minimize

PENT=[(0,1),(1,2),(2,3),(3,4),(4,0)]
W=np.array([359.0,19.0,8.0,8.0,348.0])
TH=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
THC=7.0/TH
SQ5=math.sqrt(5.0)

def H(p):
    p=np.asarray(p,float); p=p[p>0]; return float(-np.sum(p*np.log(p)))

def wtheta(q):
    q=np.asarray(q,float); s=np.sqrt(q); X=cp.Variable((5,5),symmetric=True)
    pr=cp.Problem(cp.Maximize(s@X@s), [X>>0, cp.trace(X)==1]+[X[a,b]==0 for a,b in PENT])
    try:
        pr.solve(solver="CLARABEL", tol_gap_abs=1e-12, tol_gap_rel=1e-12)
    except Exception:
        pr.solve(solver="SCS", eps=1e-9, max_iters=50000)
    return float(pr.value), X.value

def lam_th(q):
    q=np.asarray(q,float); idx=[i for i in range(5) if q[i]>0]; m=len(idx); qq=q[idx]
    if m<=1: return 0.0
    Y=cp.Variable((m+1,m+1), symmetric=True); x=cp.hstack([Y[i+1,i+1] for i in range(m)])
    cons=[Y>>0, Y[0,0]==1]+[Y[0,i+1]==Y[i+1,i+1] for i in range(m)]
    for i in range(m):
        for j in range(i+1,m):
            if (idx[i],idx[j]) in PENT or (idx[j],idx[i]) in PENT: cons.append(Y[i+1,j+1]==0)
    pr=cp.Problem(cp.Maximize(qq@cp.log(x)), cons); pr.solve(solver="CLARABEL")
    return H(qq)+float(pr.value)

def lam_inf(q):
    q=np.asarray(q,float)
    f=lambda s: math.log(wtheta(np.exp(s))[0])-float(q@s)
    r=minimize(f, np.zeros(5), method="Nelder-Mead", options=dict(maxiter=4000,xatol=1e-9,fatol=1e-12))
    return float(r.fun)

out={}
out["theta7"]=TH; out["thetaC7bar"]=THC; out["sqrt5"]=SQ5

# 1) G1: lambda(C5,U)=log sqrt5 via dual; and lam_th at uniform (known solver trouble)
try:
    out["lambda_uniform_inf"]=lam_inf(np.ones(5))
except Exception as e:
    out["lambda_uniform_inf"]="lam_inf failed: %r"%e
out["theta_uniform_at_s0"]=wtheta(np.ones(5))[0]
out["log_sqrt5"]=0.5*math.log(5)
out["lambda_uniform_TH"]=lam_th(np.ones(5))

# 2) p* optimality check for f(p)=lambda(p)+p.log w
mm=json.load(open("results/01_marton.json")); pstar=np.array(mm["pstar"]); lamstar=mm["lambda_pstar_TH"]
fpstar=lamstar+float(pstar@np.log(W))
rng=np.random.default_rng(0); bad=0; mx=-1e9
for i in range(300):
    q=rng.dirichlet(np.ones(5)*200)
    v=lam_th(q)+float(q@np.log(W)); mx=max(mx,v)
    if v>fpstar+1e-8: bad+=1
out["pstar_opt"]=dict(fpstar=fpstar,exp=math.exp(fpstar),theta=TH,perturb_max=mx,bad=bad)
print("p* optimality: f(p*)=",fpstar,"exp=",math.exp(fpstar),"theta=",TH,"bad",bad,"max perturb",mx)

# negative direction: perturb pstar slightly and check decrease
for eps in (1e-3,1e-4):
    for i in range(5):
        for j in range(5):
            if i==j: continue
            q=pstar.copy(); q[i]+=eps; q[j]-=eps
            v=lam_th(q)+float(q@np.log(W))
            if v>fpstar+1e-9: bad+=1
out["pstar_opt"]["bad_after_axis"]=bad
print("after axis perturb bad count:",bad)

# 3) window arithmetic (G1 tight c=sqrt5)
rows=[]
for x in [3.2588407547461085,3.26,3.265544,3.27,3.28,3.30,3.31,TH-1e-9]:
    rows.append(dict(x=x, y_min=7.0/x, y_max=SQ5, width=SQ5-7.0/x))
out["window"]=rows
for r in rows: print("x=%.10f ymin=%.9f ymax=%.9f"%(r["x"],r["y_min"],r["y_max"]))

# 4) C5 mixed-kernel gate: Psi_{2,1}(C5)=5 via active set on M=L_{u1}^x (I+A)
def mixed_active(q, d=2, k=1, beta=1.0, tries=200):
    u1=1.0/(2.0*math.cos(math.pi/q))
    def m(qq,off):
        M=np.zeros((qq,qq))
        for i in range(qq): M[i,i]=1.0; M[i,(i+1)%qq]=off; M[i,(i-1)%qq]=off
        return M
    M=np.kron(m(q,u1),m(q,beta)); N=q**d
    def solve_on(S):
        S=list(S)
        for it in range(60):
            try: qv=np.linalg.solve(M[np.ix_(S,S)],np.ones(len(S)))
            except Exception: return None
            if qv.min()<0: S.pop(int(np.argmin(qv))); continue
            E=1.0/qv.sum(); p=np.zeros(N); p[S]=qv/qv.sum(); g=M@p
            j=int(np.argmin(g))
            if g[j]<E-1e-12 and j not in S: S.append(j); continue
            return 1.0/E
        return None
    rng=np.random.default_rng(5); best=0
    for t in range(tries):
        s=rng.choice(N,size=rng.integers(2,min(N,15)),replace=False).tolist()
        r=solve_on(s)
        if r and r>best: best=r
    return best
out["C5_mixed_2_1"]=mixed_active(5,2,1,1.0,300)
out["C7_mixed_2_1"]=mixed_active(7,2,1,1.0,300)
print("C5 Psi_{2,1}=",out["C5_mixed_2_1"]," C7 Psi_{2,1}=",out["C7_mixed_2_1"]," 7+theta=",7+TH)

# 5) affineness numbers from recorded finite values
rec={"1/3":34.724870885797497,"1/2":111.725257,"2/3":33.3176672073940954,
     "3/4":109.483017844005,"3/5":370.1013393861,"4/5":368.207750943219}
# (d for each)
ds={"1/3":3,"1/2":4,"2/3":3,"3/4":4,"3/5":5,"4/5":5}
ks={"1/3":1,"1/2":2,"2/3":2,"3/4":3,"3/5":3,"4/5":4}
THLO=3.2588407547461085
tab=[]
for key,v in rec.items():
    th=float(eval(key))
    r=v**(1.0/ds[key])
    chord=math.exp((1-th)*math.log(TH)+th*math.log(THLO))
    tab.append(dict(theta=th,d=ds[key],k=ks[key],root=r,chord=chord,gap=chord-r))
    print("theta=%.3f d=%d root=%.6f chord=%.6f gap=%.6f"%(th,ds[key],r,chord,chord-r))
out["affineness_table"]=tab

json.dump(out, open("results/07_final_checks.json","w"), indent=1)
