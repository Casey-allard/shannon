#!/usr/bin/env python3
"""KKT-MILP global certification for n=2 (C7^2), following Stage-30 Track 30-1.

Claim: min over KKT points of energy = global min m_2(s).  Encoding:
variables p_i>=0 (sum p=1), m, z_i in {0,1}.
  (M p)_i >= m                          (dual feasibility)
  (M p)_i <= m + U (1-z_i), U=1         (complementary equality on support)
  p_i <= z_i
Then every feasible point has energy sum_i p_i (Mp)_i = m sum_i p_i = m, and
every global minimizer is feasible (z_i=1 on supp p).  Therefore minimizing m
is an exact MILP formulation of the global minimization of p^T M p.
Solved with scipy.optimize.milp (HiGHS), mip_rel_gap=1e-9.
"""
import sys, json, math, time, warnings
warnings.filterwarnings("ignore")
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; states=[(i,j) for i in range(7) for j in range(7)]
def a_of(x,y):
    a=0
    for u,v in zip(x,y):
        d=(u-v)%N
        if d in (1,6): a+=1
        elif d==0: pass
        else: return None
    return a
def Mmat(s):
    M=np.zeros((49,49))
    for i,x in enumerate(states):
        for j,y in enumerate(states):
            a=a_of(x,y)
            if a is not None: M[i,j]=s**a
    return M
def milp_kkt(s, time_limit=900.0, symmetry_cases=False):
    M=Mmat(s); NV=49; nvars=2*NV+1  # p(0..48), m=49, z=50..98
    c=np.zeros(nvars); c[49]=1.0
    integrality=np.zeros(nvars); integrality[50:]=1
    lb=np.zeros(nvars); ub=np.ones(nvars)
    # rows
    rows=[]; cols=[]; data=[]; lbs=[]; ubs=[]; r=0
    def addrow(entries,lo,hi):
        nonlocal r
        for col,val in entries: rows.append(r); cols.append(col); data.append(val)
        lbs.append(lo); ubs.append(hi); r+=1
    # sum p =1
    addrow([(i,1.0) for i in range(NV)],1.0,1.0)
    # (Mp)_i - m >= 0
    for i in range(NV):
        entries=[(j,float(M[i,j])) for j in range(NV)]+[(49,-1.0)]
        addrow(entries,0.0,np.inf)
    # (Mp)_i - m + z_i <= 1
    for i in range(NV):
        entries=[(j,float(M[i,j])) for j in range(NV)]+[(49,-1.0),(50+i,1.0)]
        addrow(entries,-np.inf,1.0)
    # p_i - z_i <= 0
    for i in range(NV):
        addrow([(i,1.0),(50+i,-1.0)],-np.inf,0.0)
    from scipy.sparse import csc_matrix
    A=csc_matrix((np.array(data), (np.array(rows),np.array(cols))), shape=(r,nvars))
    cons=LinearConstraint(A,np.array(lbs),np.array(ubs))
    t0=time.time()
    res=milp(c=c,integrality=integrality,bounds=Bounds(lb,ub),constraints=cons,
             options={"mip_rel_gap":1e-9,"time_limit":time_limit,"disp":False})
    dt=time.time()-t0
    p=None; mval=None; z=None
    if res.x is not None:
        p=res.x[:NV]; mval=float(res.x[49]); z=res.x[50:]
    return {"s":s,"status":str(res.status),"message":str(res.message),"success":bool(res.success),
            "fun":float(res.fun) if res.fun is not None else None,"m":mval,"time_s":dt,
            "support":(np.nonzero(z>0.5)[0].tolist() if z is not None else None),
            "p":(p.tolist() if p is not None else None),"z":(z.tolist() if z is not None else None),
            "mip_gap":getattr(res,"mip_gap",None)}
if __name__=="__main__":
    ss=[float(a) for a in sys.argv[1:]] or [0.70]
    out=[]
    for s in ss:
        r=milp_kkt(s); out.append(r)
        print("s=%.2f status=%s success=%s m=%s time=%.1fs support_size=%s"%(s,r["status"],r["success"],r["m"],r["time_s"],len(r["support"]) if r["support"] else None),flush=True)
    with open(OUT/("kkt_milp_n2_%s.json"%("_".join(str(x).replace('.','p') for x in ss))),"w") as f:
        f.write(json.dumps({"rows":out},indent=2)+"\n")
