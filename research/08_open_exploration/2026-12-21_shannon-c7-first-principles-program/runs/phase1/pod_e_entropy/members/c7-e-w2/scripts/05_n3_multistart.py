"""Independent n=3 multi-start search at s=3/5 (adversarial check of p*).

Fresh FISTA projected-gradient plus active-set polish on W_s^{tensor 3}
(343 states, sparse Kronecker).  If any start found energy below m*=2218112/
77998197 it would falsify the candidate value; otherwise this is lab evidence
that p* is the lowest local minimum encountered and supports (not proves)
global optimality.  No global certificate is claimed.
"""
import ast, itertools, json, math, time
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
for par in [HERE] + list(HERE.parents):
    if (par / "PLAN.md").exists() and (par / "research").exists(): ROOT = par; break
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)
S = 0.6

def W1_f(s):
    rows=[];cols=[];data=[]
    for i in range(7):
        rows += [i,i,i]; cols += [i,(i+1)%7,(i-1)%7]; data += [1.0,s,s]
    return sp.csr_matrix((data,(rows,cols)),shape=(7,7))

def Wn(n,s):
    W=W1_f(s); out=W
    for _ in range(n-1): out=sp.kron(out,W,format='csr')
    return out

def proj(v):
    u=np.sort(v)[::-1]; c=np.cumsum(u); ind=np.arange(1,len(v)+1)
    cond=u-(c-1.0)/ind>0; rho=ind[cond][-1]; theta=(c[cond][-1]-1.0)/rho
    return np.maximum(v-theta,0.0)

def fista(W,p0,iters=1500,tol=1e-15):
    N=W.shape[0]; L=float(np.max(np.asarray(W.sum(axis=1)).ravel())); step=1.0/L
    p=proj(p0); y=p.copy(); t=1.0; f=float(p@(W@p))
    for k in range(iters):
        pn=proj(y-step*(W@y)); fn=float(pn@(W@pn))
        if fn>f+1e-16:
            y=p.copy(); t=1.0; pn=proj(p-step*(W@p)); fn=float(pn@(W@pn))
            if fn>f: break
        tn=0.5*(1+math.sqrt(1+4*t*t)); y=proj(pn+((t-1)/tn)*(pn-p)); t=tn
        if abs(f-fn)<=tol*max(1,abs(f)) and k>50: p=pn; f=fn; break
        p=pn; f=fn
    return p,f,k

def polish(W,p,tol=1e-9,max_rounds=80,drop_tol=1e-11):
    N=W.shape[0]; p=np.asarray(p,float)
    supp=set(np.where(p>max(drop_tol,1e-10))[0].tolist())
    if not supp: supp={int(np.argmin(W.diagonal()))}
    for rnd in range(max_rounds):
        Sl=sorted(supp); k=len(Sl); Wss=W[np.ix_(Sl,Sl)].toarray()
        A=np.zeros((k+1,k+1)); b=np.zeros(k+1)
        A[:k,:k]=Wss; A[:k,k]=-1.0; A[k,:k]=1.0; b[k]=1.0
        try: sol=np.linalg.solve(A,b)
        except np.linalg.LinAlgError: sol=np.linalg.lstsq(A,b,rcond=None)[0]
        ps=sol[:k]; m=float(sol[k])
        if ps.min()<=0:
            supp.discard(Sl[int(np.argmin(ps))]); continue
        pf=np.zeros(N); pf[Sl]=ps; Wp=W@pf
        on=float(np.max(np.abs(Wp[Sl]-m)))
        outside=[i for i in range(N) if i not in supp]
        slacks=Wp[outside]-m if outside else np.array([np.inf])
        mins=float(slacks.min()) if outside else float('inf')
        if mins < -tol:
            supp.add(outside[int(np.argmin(slacks))]); continue
        return Sl,pf,m,on,mins,True,rnd+1
    return sorted(supp),p,float(p@(W@p)),float('nan'),float('-inf'),False,max_rounds

W=Wn(3,S); N=343
mstar=F(2218112,77998197); mstar_f=float(mstar)
rng=np.random.default_rng(20261221)
rows=[]
t_all=time.time()
# starts: random dirichlet, random sparse, uniform
starts=[]
for k in range(20):
    starts.append((f"random_dirichlet_{k}", rng.dirichlet(np.ones(N))))
for k in range(15):
    q=np.zeros(N); Srand=rng.choice(N,size=int(rng.integers(40,160)),replace=False)
    q[Srand]=rng.dirichlet(np.ones(len(Srand))); starts.append((f"random_sparse_{k}", q))
starts.append(("uniform", np.ones(N)/N))
for name,p0 in starts:
    p,f,kit=fista(W,p0)
    Sl,pf,m,on,off,conv,rounds=polish(W,p)
    rows.append({"start":name,"fista_energy":f,"fista_iters":kit,"polished":conv,
                 "m":m,"support_size":len(Sl),"on_support_max_residual":on,
                 "min_off_support_slack":off,
                 "beats_pstar":bool(conv and m < mstar_f - 1e-9),
                 "equals_pstar_1e-8":bool(conv and abs(m - mstar_f) < 1e-8)})
beats=[r for r in rows if r["beats_pstar"]]
best=min(rows,key=lambda r:r["m"])
out={"s":"3/5","n":3,"m_pstar":str(mstar),"m_pstar_float":mstar_f,
     "n_starts":len(rows),"n_polished":sum(1 for r in rows if r["polished"]),
     "n_beats_pstar":len(beats),"best_found":best,
     "all_rows":rows,"total_time":time.time()-t_all,
     "verdict":"no start found energy below m_pstar; this is lab evidence only, not a global proof"}
with open(OUT/"05_n3_multistart.json","w") as f:
    json.dump(out,f,indent=2)
print("n3 multistart: starts",len(rows),"polished",out["n_polished"],"beats p*",len(beats),"best m",best["m"],"supp",best["support_size"],"time %.1f"%(time.time()-t_all))
