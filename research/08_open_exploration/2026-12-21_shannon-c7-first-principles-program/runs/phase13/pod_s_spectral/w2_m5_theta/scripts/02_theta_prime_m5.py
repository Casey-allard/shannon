#!/usr/bin/env python3
r"""Schrijver theta' for all 14 m=5 quotient reps via exact LP with violated-cut generation.

Start from the theta LP (no f>=0); compute f(x)=y0+2 sum_p y_p cos(k_p.x).
If min_x f(x)<0, add the most violated rows x as inequalities f(x)>=0 and re-solve.
At termination min_x f(x)>=-tol, so the LP includes all (active) nonnegativity
constraints; objective equals theta'.
"""
import json, math, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import m5_lib as L
OUT=HERE.parent/"outputs"; P=7; N=2401; NV=1201
u1=1/(2*math.cos(math.pi/7)); thetaC7=7/(1+2*u1); target=thetaC7**5/7
with open(HERE.parents[3]/"phase13/pod_s_spectral/lead/outputs/m5_line_orbits.json") as f: lead=json.load(f)
reps=[tuple(o["rep"]) for o in lead["orbits"]]
t0=time.time(); C=L.cos_matrix(); print('C built',round(time.time()-t0,1),flush=True)
out={"method":"cut-generation LP: theta LP then add violated f(x)>=0 cuts until min_x f>=-1e-8","theta_C7":thetaC7,"target_theta5_over7":target,"reps":{}}
tol=1e-8
for v in reps:
    tr=time.time(); vv,H,pi,S=L.build(v); deg=len(S); Srep=L.s_representatives(S)
    rows=[np.concatenate([[1.0],2*np.ones(NV-1)])]
    for s in Srep:
        si=L.IDX4[s]; rows.append(np.concatenate([[1.0],2*C[si]]))
    Aeq=np.array(rows); beq=np.zeros(len(rows)); beq[0]=1.0
    c=np.zeros(NV); c[0]=-N
    cuts=[]; it=0; res=None; fmin_history=[]
    while True:
        kw=dict(A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*NV,method='highs')
        if cuts:
            Aub=np.array([-np.concatenate([[1.0],2*C[x]]) for x in cuts]); kw['A_ub']=Aub; kw['b_ub']=np.zeros(len(cuts))
        res=linprog(c,**kw); it+=1
        if not res.success: break
        y=np.asarray(res.x); f=y[0]+2*(C@y[1:]); mn=float(f.min()); fmin_history.append(mn)
        if mn>=-tol: break
        # add up to 30 most violated x not already cut
        order=np.argsort(f); added=0
        for x in order:
            if f[x] < -tol and int(x) not in cuts:
                cuts.append(int(x)); added+=1
                if added>=30: break
        if added==0: break
    rec={"rep":list(v),"degree":deg,"iterations":it,"cuts":len(cuts),"fmin_history":fmin_history,"success":bool(res.success),"status":str(res.message)}
    if res.success:
        val=float(-res.fun); rec["value"]=val; rec["theta_prime_minus_target"]=val-target; rec["theta_prime_tight"]=abs(val-target)<1e-8
        rec["primal_obj"]=float(res.fun); rec["F0_pairvar"]=float(res.x[0]); rec["F_nonzero_count"]=int((res.x>1e-12).sum())
        try:
            marg=np.asarray(res.eqlin.marginals); rec["dual_obj"]=float(beq@marg); rec["duality_gap"]=float(abs(res.fun-beq@marg))
        except Exception as exc: rec["dual_error"]=repr(exc)
        rec["final_min_f"]=float((res.x[0]+2*(C@res.x[1:])).min())
    out["reps"][str(v)]=rec; out["seconds_total"]=round(time.time()-t0,1)
    with open(OUT/"02_theta_prime_m5.json","w") as f: json.dump(out,f,indent=2)
    print(tuple(v),'deg',deg,'thetap',rec.get("value"),'tight',rec.get("theta_prime_tight"),'it',it,'cuts',len(cuts),'minf',rec.get("final_min_f"),'gap',rec.get("duality_gap"),'elapsed',round(time.time()-tr,1),flush=True)
print('DONE total',round(time.time()-t0,1),'tight',[v for v,r in out["reps"].items() if r.get("theta_prime_tight")])
