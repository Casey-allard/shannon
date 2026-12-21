#!/usr/bin/env python3
r"""Compute theta (Delsarte LP) for all 14 m=5 line quotient reps; optional theta' if --prime."""
import json, math, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import m5_lib as L
OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
P=7; N=2401; NV=1+1200
u1=1/(2*math.cos(math.pi/7)); thetaC7=7/(1+2*u1); target=thetaC7**5/7
lead=json.load(open(HERE.parents[3]/"phase13/pod_s_spectral/lead/outputs/m5_line_orbits.json"))
reps=[tuple(o["rep"]) for o in lead["orbits"]]
print('theta C7',thetaC7,'target theta^5/7',target,'reps',len(reps),flush=True)
t0=time.time(); C=L.cos_matrix(); print('C',C.shape,'built',round(time.time()-t0,1),flush=True)
# sum row: y0 + 2 sum y_p =1
out={"theta_C7":thetaC7,"theta_C7_pow5":thetaC7**5,"target_theta5_over7":target,"C_shape":list(C.shape),"reps":{},"seconds_C":round(time.time()-t0,2)}
prime='--prime' in sys.argv
for v in reps:
    tr=time.time(); vv,H,pi,S=L.build(v); deg=len(S); Srep=L.s_representatives(S)
    rows=[np.concatenate([[1.0],2*np.ones(NV-1)])]
    for s in Srep:
        si=L.IDX4[s]; rows.append(np.concatenate([[1.0],2*C[si]]))
    Aeq=np.array(rows); beq=np.zeros(len(rows)); beq[0]=1.0
    c=np.zeros(NV); c[0]=-N
    res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*NV,method='highs')
    rec={"rep":list(v),"degree":deg,"S_size":deg,"zero_in_S":(0,0,0,0) in set(S),"symmetric_S":all(tuple((-x)%P for x in s) in set(S) for s in S),"S_rep_count":len(Srep)}
    # spectrum via Fourier over all k in Z7^4
    K=np.array(L.ELEMS4,dtype=int); Sarr=np.array(S,dtype=int)
    lam=np.zeros(len(K),dtype=complex)
    for s in S:
        ang=2*np.pi*((K@s)%P)/P; lam+=np.cos(ang)+1j*np.sin(ang)
    lr=lam.real; li=lam.imag
    rec["spectrum"]={"lambda0":float(lr[0]),"real_min":float(lr.min()),"real_max":float(lr.max()),"max_abs_imag":float(np.max(np.abs(li))),"distinct_count":int(len(np.unique(np.round(lr,8))))}
    rec["theta"]={"success":bool(res.success),"value":None if not res.success else float(-res.fun),"status":str(res.message),"primal_obj":None if not res.success else float(res.fun),"constraints":int(Aeq.shape[0])}
    if res.success:
        y=np.asarray(res.x); rec["theta"]["F0_pairvar"]=float(y[0]); rec["theta"]["F_nonzero_count"]=int((y>1e-12).sum())
        rec["theta"]["y"]=[float(x) for x in y]
        try:
            marg=np.asarray(res.eqlin.marginals); rec["theta"]["dual_y"]=[float(x) for x in marg]
            rec["theta"]["dual_obj"]=float(beq@marg); rec["theta"]["duality_gap"]=float(abs(res.fun-beq@marg))
        except Exception as exc: rec["theta"]["dual_error"]=repr(exc)
        val=float(-res.fun); rec["theta_tight"]=abs(val-target)<1e-8; rec["theta_minus_target"]=val-target
    if prime:
        tp=time.time(); Aub=-np.concatenate([np.ones((N,1)),2*C],axis=1); bub=np.zeros(N)
        resp=linprog(c,A_eq=Aeq,b_eq=beq,A_ub=Aub,b_ub=bub,bounds=[(0,None)]*NV,method='highs')
        rec["theta_prime"]={"success":bool(resp.success),"value":None if not resp.success else float(-resp.fun),"status":str(resp.message),"seconds":round(time.time()-tp,2)}
        if resp.success:
            rec["theta_prime"]["duality_gap"]=float(abs(resp.fun-beq@np.asarray(resp.eqlin.marginals))) if hasattr(resp,'eqlin') else None
            valp=float(-resp.fun); rec["theta_prime_tight"]=abs(valp-target)<1e-8; rec["theta_prime_minus_target"]=valp-target
    out["reps"][str(tuple(v))]=rec
    print(tuple(v),'deg',deg,'theta',rec["theta"]["value"],'tight',rec.get("theta_tight"),'gap',rec["theta"].get("duality_gap"),'specimag',rec["spectrum"]["max_abs_imag"],'elapsed',round(time.time()-tr,1),flush=True)
    # save incremental
    out["seconds_total"]=round(time.time()-t0,1)
    with open(OUT/("01_theta_m5.json" if not prime else "01_theta_m5_prime.json"),"w") as f: json.dump(out,f,indent=2)
print('DONE total',round(time.time()-t0,1),'tight reps',[v for v,r in out["reps"].items() if r.get("theta_tight")])
