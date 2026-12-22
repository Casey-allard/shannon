#!/usr/bin/env python3
"""Phase-33: adversarial minimization of support-conditioned barG at n9
levels given global (mu,v); support classes s=1,2,3, Y in[0,ln s].
Also records G3_adj reported value comparison (formula not rederived)."""
import json, math, itertools
import numpy as np
from scipy.optimize import minimize
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
P32=HERE.parents[4]/"phase32/pod_e_entropy/members/c7-e-w4/outputs/envelope_all.json"
def Gf(mu,v,L):
    if v<1e-15: return 0.0
    d=L-mu
    if d<=1e-13: return mu-math.log(mu) if mu>0 else 0.0
    val=(d*d*math.exp(v/d)+v*math.exp(-d))/(d*d+v); return math.log(val)
def Gsafe(mu,v,L):
    if v<1e-15: return 0.0
    L=float(L)
    if mu>=L-1e-12: return max(0.0,mu-math.log(mu) if mu>0 else 0.0)
    return Gf(mu,v,L)
def barG_vals(glob_mu,m2,m3,mu2,mu3,v2,v3):
    m1=max(0.0,min(1.0,1.0-m2-m3)); m2=max(0.0,float(m2)); m3=max(0.0,float(m3))
    L2=math.log(2); L3=math.log(3)
    mu2=min(L2,max(0.0,float(mu2))); mu3=min(L3,max(0.0,float(mu3)))
    v2=min(mu2*(L2-mu2),max(0.0,float(v2))); v3=min(mu3*(L3-mu3),max(0.0,float(v3)))
    g2=Gsafe(mu2,v2,L2); g3=Gsafe(mu3,v3,L3)
    terms=[m1, m2*math.exp(max(-50,min(50,g2-mu2))), m3*math.exp(max(-50,min(50,g3-mu3)))]
    S=sum(t for t in terms if t>0)
    return glob_mu+math.log(S) if S>0 else -1e9
def solve_level(mu,v,trials=250):
    L2=math.log(2); L3=math.log(3); rng=np.random.default_rng(20270301)
    # baseline all mass s3: mu3=mu, v3=v; all mass s3 feasible 0<=v<=mu(L3-mu)
    best={"val":Gsafe(mu,v,L3),"x":None,"label":"all_s3"}
    # variables x=[m2,m3,mu2,mu3,v2,v3]? keep 5 variables m2,m3,mu2,mu3,v2 (v3 solved?) simpler 6 incl v3 with constraints
    def obj(x): return barG_vals(mu,x[0],x[1],x[2],x[3],x[4],x[5])
    def con_mean(x): return x[0]*x[2]+x[1]*x[3]-mu
    def con_var(x): return x[0]*(x[4]+x[2]**2)+x[1]*(x[5]+x[3]**2)-mu**2-v
    def con_sum(x): return 1.0-x[0]-x[1]
    bounds=[(0,1),(0,1),(0,L2),(0,L3),(0,L2**2/4),(0,L3**2/4)]
    cons=[{"type":"eq","fun":con_mean},{"type":"eq","fun":con_var},{"type":"ineq","fun":con_sum}]
    for tr in range(trials):
        m2=rng.random()*.8; m3=1-m2; # often sum1; random m1 maybe
        if tr%2==1: m1=rng.random()*.8; m2=rng.random()*(1-m1); m3=1-m1-m2
        mu2=m2*min(1.0,max(0.001,rng.uniform(0,L2))); mu3=(mu-m2*mu2)/m3 if m3>1e-9 else 0
        # fallback initial valid mean: choose mu2,mu3 around mu
        if not (0<=mu2<=L2 and 0<=mu3<=L3): mu2=0.0; mu3=mu/max(m3,1e-9); mu2=min(L2,mu2)
        v2=rng.random()*mu2*(L2-mu2)*.8; v3=rng.random()*max(0,mu3*(L3-mu3))*.8
        x0=np.array([m2,m3,mu2,mu3,v2,v3])
        res=minimize(obj,x0,method='SLSQP',bounds=bounds,constraints=cons,options={'maxiter':250,'ftol':1e-12})
        if res.success or res.fun<best["val"]:
            x=res.x; viol=max(abs(con_mean(x)),abs(con_var(x)),max(0,-con_sum(x)))
            if viol<1e-7 and obj(x)<best["val"]-1e-11:
                best={"val":float(obj(x)),"x":[float(z) for z in x],"label":"SLSQP_trial%d"%tr,"viol":float(viol),"success":bool(res.success)}
    return best
with open(P32) as f: d=json.load(f)
r=next(x for x in d["rows"] if x["label"]=="n9best")
levels=[]
for i in range(9):
    mu=r["EY"][i]; v=r["VarY"][i]
    if v<1e-14:
        sol={"val":0.0,"x":None,"label":"det/v0"}
    else:
        sol=solve_level(mu,v,trials=220)
    levels.append({"i":i+1,"mu_global":mu,"v_global":v,"G_global":r["G_Lln3"][i],"barG_actual":r["Gcond"][i],"adv_min":sol})
    print(i+1,"mu",mu,"v",v,"barG_actual",r["Gcond"][i],"adv_min",sol["val"],sol.get("label"),flush=True)
sum_adv=sum(x["adv_min"]["val"] for x in levels)
out={"n9_R_J":r["R_J"],"n9_R2":r["R2"],"n9_gap":r["gap"],"n9_sumG2":r["sumG_Lln3"],"n9_sumbarG_actual":r["sumGcond"],"n9_RJ_plus_barG_actual":r["R_J_plus_sumGcond"],
     "levels":levels,"sum_barG_adv_min":sum_adv,"RJ_plus_barG_adv_min":r["R_J"]+sum_adv,
     "G3_adj_reported":0.006262482274,"R2_actual":0.006290758767,"G3_residual":0.006290758767-0.006262482274,
     "G3_raw_reported_w2":0.006262554597648906,"note":"Adversarial min of barG over class masses/conditional means/variances preserving global (mu,v) per level; SLSQP multi-start numeric; G3_adj value from brief, formula not rederived; not all-crystal G3."}
with open(OUT/"adversarial_barG.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("SUM barG actual",r["sumGcond"],"adv_min",sum_adv,"RJ+adv",r["R_J"]+sum_adv,"G3 residual",out["G3_residual"])
