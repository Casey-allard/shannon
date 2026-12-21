#!/usr/bin/env python3
"""Phase-6 task 2/3: more extensive optimization/search on the s=u1 face
M_n = ker A_n ∩ Delta (all points are global minimizers at u1).
n=2: many LP vertices (random objectives), deduplicated, plus SLSQP minimization
     of TRMI beta over the face from best vertices.
n=3: many random-objective LP vertices + random convex mixes.
Report min beta, min Delta, max q_x, min RENYI(3/2) ratio, min RENYI-LP margin,
and compare entropy/collision sufficient floors Delta>=ln(theta)/8,
q_x<=theta^{-n/8}.
"""
import json, math, itertools, time
import numpy as np
from scipy.optimize import linprog, minimize
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
W1=np.eye(7)+u1*A
def build_n(n):
    states=list(itertools.product(range(7),repeat=n)); Nn=7**n
    W=np.ones((1,1)); 
    for _ in range(n): W=np.kron(W,W1)
    Ac=np.zeros((Nn,Nn))
    for i,x in enumerate(states):
        for j,y in enumerate(states):
            a=0; ok=True
            for u,v in zip(x,y):
                d=(u-v)%N
                if d in (1,6): a+=1
                elif d==0: pass
                else: ok=False; break
            if ok: Ac[i,j]=a
    return states,W,Ac
def constraints(n,states):
    act=[k for k in itertools.product([0,1,6,2,5],repeat=n) if any(t!=0 for t in k)]
    rows=[]
    for xi in act:
        ph=[-2*math.pi*sum(a*b for a,b in zip(xi,x))/7 for x in states]
        rows.append(np.cos(ph)); rows.append(np.sin(ph))
    return np.array(rows)
def metrics(p,W,Ac,n,state_cache):
    p=np.asarray(p,float); p=np.clip(p,0,None); p/=p.sum(); m=float(p@W@p)
    H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    q=(p[:,None]*p[None,:]*W)/m; qpos=q[q>1e-300]; Hq=-float(np.sum(qpos*np.log(qpos)))
    qx=float(np.sum(p*p))/m; I=2*H-Hq; Delta=(H+math.log(m))/n; beta=Delta/(I/n) if I>0 else None
    Lam=float(p@(W*Ac)@p)/m/n
    # Renyi 3/2 via matrix W^(3/2) (u1^{3/2}) dense
    Wr=state_cache["Wr"]; fr=float(p@Wr@p); D=2*math.log(fr/(m**1.5)); ren=8*n*Delta/D
    eta=1-qx; Ln=-math.log(m)
    if n==1: F=qx+eta*math.sqrt(u1)
    else:
        th=(n*Lam/eta-1)/(n-1); F=qx+eta*((1-th)*math.sqrt(u1)+th*u1**(n/2))
    B=Ln+2*math.log(F); lp=8*n*Delta-B
    return {"m":m,"H":H,"Hq":Hq,"Delta":Delta,"qx":qx,"Lambda":Lam,"I_over_n":I/n,"beta":beta,"D32":D,
            "RENYI32_ratio":ren,"B_LP":B,"LP_margin":lp,
            "TRMI_pass":bool(beta is not None and beta>=0.125),"RENYI32_pass":bool(ren>=1),"RENYI_LP_pass":bool(lp>=0)}
def solve_face(n,n_lp=250,n_mix=200,seed=0,slsqp=False):
    states,W,Ac=build_n(n); Nn=7**n
    r=u1**1.5; Wr=np.ones((1,1))
    for _ in range(n): Wr=np.kron(Wr,W1)  # wrong Wr uses W1; fix below
    Wr=np.eye(Nn)
    # build Wr as kron of (I+rA)
    Wr=np.ones((1,1)); M=np.eye(7)+r*A
    for _ in range(n): Wr=np.kron(Wr,M)
    cache={"Wr":Wr}
    R=constraints(n,states); Aeq=np.vstack([np.ones((1,Nn)),R]); beq=np.zeros(Aeq.shape[0]); beq[0]=1.0
    rng=np.random.default_rng(seed); rows=[]; verts=[]
    p0=np.ones(Nn)/Nn; rows.append({"label":"uniform",**metrics(p0,W,Ac,n,cache)})
    t0=time.time()
    for k in range(n_lp):
        c=rng.normal(size=Nn); res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=(0,1),method='highs')
        if not res.success: continue
        p=np.clip(res.x,0,None); p/=p.sum()
        # dedupe
        if any(np.linalg.norm(p-v)<1e-7 for v in verts): continue
        verts.append(p); rows.append({"label":"LP%d"%k,**metrics(p,W,Ac,n,cache)})
    for k in range(n_mix):
        if not verts: break
        idx=rng.choice(len(verts),size=min(6,len(verts)),replace=False); w=rng.dirichlet(np.ones(len(idx)))
        p=sum(wi*verts[i] for wi,i in zip(w,idx)); p/=p.sum(); rows.append({"label":"mix%d"%k,**metrics(p,W,Ac,n,cache)})
    extra=[]
    if slsqp and n==2 and verts:
        # SLSQP minimize beta over face, variables p
        def beta_fun(p):
            p=np.asarray(p,float); p=np.clip(p,0,None); s=p.sum()
            if s<=0: return 1e3
            p=p/s; mm=metrics(p,W,Ac,n,cache); return mm["beta"] if mm["beta"] is not None else 1e3
        cons=[{"type":"eq","fun":lambda p: np.dot(R,p),"jac":lambda p: R},
              {"type":"eq","fun":lambda p: np.sum(p)-1,"jac":lambda p: np.ones(Nn)}]
        for v in sorted(verts,key=lambda v:metrics(v,W,Ac,n,cache)["beta"])[:3]:
            res=minimize(beta_fun,v,method='SLSQP',bounds=[(0,1)]*Nn,constraints=cons,options={"maxiter":120,"ftol":1e-10})
            if res.success:
                p=np.clip(res.x,0,None); p/=p.sum(); mm=metrics(p,W,Ac,n,cache); rows.append({"label":"SLSQP","success":True,**mm}); extra.append(mm)
    def minrow(key):
        cand=[x for x in rows if x.get(key) is not None]; return min(cand,key=lambda x:x[key])
    out={"n":n,"rows":len(rows),"unique_vertices":len(verts),"time_s":time.time()-t0,
         "min_beta":minrow("beta"),"min_Delta":minrow("Delta"),"max_qx":max(rows,key=lambda x:x["qx"]),
         "min_RENYI32":minrow("RENYI32_ratio"),"min_LP_margin":minrow("LP_margin"),
         "violations_TRMI":[x for x in rows if not x["TRMI_pass"]],
         "floor_Delta_ln_theta_over_8":math.log(theta)/8,
         "floor_qx_theta_minus_n_over_8":theta**(-n/8.0),
         "all_Delta_ge_floor":all(x["Delta"]>=math.log(theta)/8 for x in rows),
         "all_qx_le_floor":all(x["qx"]<=theta**(-n/8.0) for x in rows)}
    return out,rows
if __name__=="__main__":
    res={"u1":u1,"theta":theta,"faces":{}}
    for n,nlp,nmix,seed,sl in [(2,350,200,7,True),(3,120,150,8,False)]:
        o,rows=solve_face(n,n_lp=nlp,n_mix=nmix,seed=seed,slsqp=sl)
        res["faces"][str(n)]=o
        print("n=%d rows=%d uniqV=%d min_beta=%.6f minDelta=%.6f maxqx=%.6f minRENYI=%.6f minLPmargin=%.6f DeltaOK=%s qxOK=%s t=%.1f"%(
            n,o["rows"],o["unique_vertices"],o["min_beta"]["beta"],o["min_Delta"]["Delta"],o["max_qx"]["qx"],
            o["min_RENYI32"]["RENYI32_ratio"],o["min_LP_margin"]["LP_margin"],o["all_Delta_ge_floor"],o["all_qx_le_floor"],o["time_s"]),flush=True)
        with open(OUT/("u1_face_opt_n%d_rows.json"%n),"w") as f: f.write(json.dumps(rows,indent=2)+"\n")
    with open(OUT/"u1_face_opt_summary.json","w") as f: f.write(json.dumps(res,indent=2)+"\n")
