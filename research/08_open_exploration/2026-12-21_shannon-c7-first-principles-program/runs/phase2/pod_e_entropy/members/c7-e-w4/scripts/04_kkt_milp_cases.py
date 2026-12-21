#!/usr/bin/env python3
"""KKT-MILP with the Stage-30 four-case symmetry decomposition for n=2 (C7^2).

By vertex transitivity (translations) and the B2 stabilizer of (0,0), any global
minimizer can be translated so that a maximum-weight vertex is at (0,0); B2 then
reduces the support pattern at (0,0) to four cases:
  A  : (0,0) isolated in supp -> z_0=1, z_j=0 on all 48 other vertices, p_0=m
  B2 : (0,0) has diagonal neighbour (1,1) and no Hamming-1 neighbour:
       z_0=z_{(1,1)}=1, z=0 on {(0,±1),(±1,0)}
  B1a: (0,0) has horizontal neighbour (0,1) and no vertical neighbour:
       z_0=z_{(0,1)}=1, z=0 on {(±1,0)}
  B1b: (0,0) has (0,1) and (1,0): z_0=z_{(0,1)}=z_{(1,0)}=1
Plus WLOG p_i <= p_0 (0 is a maximum-weight vertex).
Every global minimizer satisfies at least one case (after translation/B2), and
every feasible MILP point is a KKT point with energy m, so min over all cases of
the MILP optimum equals the global minimum m_2(s).
"""
import sys, os, json, math, time, warnings
warnings.filterwarnings("ignore")
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; states=[(i,j) for i in range(7) for j in range(7)]; idx={v:i for i,v in enumerate(states)}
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
def solve_case(s, case, time_limit=1800.0):
    M=Mmat(s); NV=49; nvars=2*NV+1
    c=np.zeros(nvars); c[49]=1.0
    integrality=np.zeros(nvars); integrality[50:]=1
    lb=np.zeros(nvars); ub=np.ones(nvars)
    # valid objective upper bound from known feasible candidate p2 at s=.6 (not used for soundness of lower bound; only sizing)
    if abs(s-0.6)<1e-12: ub[49]=0.09325708
    rows=[];cols=[];data=[];lbs=[];ubs=[];r=0
    def addrow(entries,lo,hi):
        nonlocal r
        for col,val in entries:
            rows.append(r);cols.append(col);data.append(val)
        lbs.append(lo);ubs.append(hi);r+=1
    # bounds/fix z and p_0=m constraints
    zfix={}
    def zi(v): return idx[v]
    if case=="A":
        zfix[0]=1
        for j in range(49):
            if j!=0: zfix[j]=0
    elif case=="B2":
        zfix[0]=1; zfix[zi((1,1))]=1
        for v in [(0,1),(0,6),(1,0),(6,0)]: zfix[zi(v)]=0
    elif case=="B1a":
        zfix[0]=1; zfix[zi((0,1))]=1
        for v in [(1,0),(6,0)]: zfix[zi(v)]=0
    elif case=="B1b":
        zfix[0]=1; zfix[zi((0,1))]=1; zfix[zi((1,0))]=1
    else: raise ValueError(case)
    fixed_bounds=[]
    for i,v in zfix.items():
        lb[50+i]=v; ub[50+i]=v
    addrow([(i,1.0) for i in range(NV)],1.0,1.0)
    # KKT
    for i in range(NV):
        addrow([(j,float(M[i,j])) for j in range(NV)]+[(49,-1.0)],0.0,np.inf)
    for i in range(NV):
        addrow([(j,float(M[i,j])) for j in range(NV)]+[(49,-1.0),(50+i,1.0)],-np.inf,1.0)
    for i in range(NV):
        addrow([(i,1.0),(50+i,-1.0)],-np.inf,0.0)
    # max at 0: p_i <= p_0
    for i in range(1,NV):
        addrow([(i,1.0),(0,-1.0)],-np.inf,0.0)
    # Stage-30 KKT-sound linear cuts
    # (i) p_i <= m
    for i in range(NV):
        addrow([(i,1.0),(49,-1.0)],-np.inf,0.0)
    # (ii) 2x2 clique Q: sum_Q p <= 4 m/(1+s)^2
    cq=4.0/((1.0+s)**2)
    for i in range(7):
        for j in range(7):
            vs=[idx[((i+di)%7,(j+dj)%7)] for di in (0,1) for dj in (0,1)]
            addrow([(v,1.0) for v in vs]+[(49,-cq)],-np.inf,0.0)
    # (iii) Hamming-1 edge: p_u+p_v <= 2 m/(1+s)
    ce=2.0/(1.0+s)
    for i in range(7):
        for j in range(7):
            u=idx[(i,j)]
            for v in [idx[((i+1)%7,j)],idx[(i,(j+1)%7)]]:
                addrow([(u,1.0),(v,1.0),(49,-ce)],-np.inf,0.0)
    # (iv) row/column fiber F: sum_F p <= m/m1(s)
    if abs(s-0.6)<1e-12:
        m1=31.0/101.0
    else:
        m1=(s*s-s-1)/(s*s+s-5) if s<0.6180339887498949 else (1+s)/(4+2*s)
    cf=1.0/m1
    for i in range(7):
        F=[idx[(i,j)] for j in range(7)]
        addrow([(v,1.0) for v in F]+[(49,-cf)],-np.inf,0.0)
    for j in range(7):
        F=[idx[(i,j)] for i in range(7)]
        addrow([(v,1.0) for v in F]+[(49,-cf)],-np.inf,0.0)
    if case=="A":
        addrow([(0,1.0),(49,-1.0)],0.0,0.0)  # p0=m
    A=csc_matrix((np.array(data),(np.array(rows),np.array(cols))),shape=(r,nvars))
    cons=LinearConstraint(A,np.array(lbs),np.array(ubs))
    t0=time.time()
    if os.environ.get("USE_HIGHSPY")=="1":
        import highspy
        Acsc=A.tocsc()
        lp=highspy.HighsLp()
        lp.num_col_=nvars; lp.num_row_=r
        lp.col_cost_=c.tolist(); lp.col_lower_=lb.tolist(); lp.col_upper_=ub.tolist()
        lp.row_lower_=lbs; lp.row_upper_=ubs
        lp.a_matrix_.format_=highspy.MatrixFormat.kColwise
        lp.a_matrix_.start_=Acsc.indptr.tolist(); lp.a_matrix_.index_=Acsc.indices.tolist(); lp.a_matrix_.value_=Acsc.data.tolist()
        lp.a_matrix_.num_col_=nvars; lp.a_matrix_.num_row_=r
        tp=[highspy.HighsVarType.kInteger if integrality[i] else highspy.HighsVarType.kContinuous for i in range(nvars)]
        lp.integrality_=tp
        h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",int(os.environ.get("HIGHS_THREADS","4")))
        h.setOptionValue("mip_rel_gap",1e-9); h.setOptionValue("time_limit",float(time_limit))
        h.passModel(lp); h.run()
        dt=time.time()-t0
        info=h.getInfo(); sol=h.getSolution(); st=h.getModelStatus()
        # model status 7 optimal? use info.primal_solution_status
        fun=info.objective_function_value if info.primal_solution_status>0 else None
        out={"s":s,"case":case,"status":str(st),"message":"highspy","success":bool(st==highspy.HighsModelStatus.kOptimal or (info.mip_gap is not None and info.mip_gap<=1e-8 and info.primal_solution_status>0)),"fun":(float(fun) if fun is not None and math.isfinite(fun) else None),"time_s":dt,"mip_gap":getattr(info,"mip_gap",None)}
        if info.primal_solution_status>0:
            xv=np.array(sol.col_value)
            p=xv[:NV]; z=xv[50:]
            out["m"]=float(xv[49]); out["support"]=np.nonzero(z>0.5)[0].tolist()
            out["p_nonzero"]=np.nonzero(p>1e-8)[0].tolist()
        return out
    res=milp(c=c,integrality=integrality,bounds=Bounds(lb,ub),constraints=cons,
             options={"mip_rel_gap":1e-9,"time_limit":time_limit,"disp":False})
    dt=time.time()-t0
    out={"s":s,"case":case,"status":str(res.status),"message":str(res.message),
         "success":bool(res.success),"fun":(float(res.fun) if res.fun is not None else None),
         "time_s":dt,"mip_gap":getattr(res,"mip_gap",None)}
    if res.x is not None:
        p=res.x[:NV]; z=res.x[50:]
        out["m"]=float(res.x[49]); out["support"]=np.nonzero(z>0.5)[0].tolist()
        out["p_nonzero"]=np.nonzero(p>1e-8)[0].tolist()
    return out
if __name__=="__main__":
    specs=sys.argv[1:] or ["0.70"]
    allrows=[]
    for spec in specs:
        if ":" in spec:
            s,case=spec.split(":"); s=float(s); case_list=[case]
        else:
            s=float(spec); case_list=["A","B2","B1a","B1b"]
        cases=[]
        for case in case_list:
            r=solve_case(s,case); cases.append(r)
            print("s=%.2f case=%s status=%s success=%s fun=%s time=%.1fs support=%s"%(s,case,r["status"],r["success"],r["fun"],r["time_s"],r.get("support")),flush=True)
        feas=[r for r in cases if r["success"] and r["fun"] is not None]
        best=min(feas,key=lambda r:r["fun"]) if feas else None
        allrows.append({"s":s,"cases":cases,"best_case":best["case"] if best else None,
                        "best_fun":best["fun"] if best else None,"best_support":best.get("support") if best else None})
        print("=== s=%.2f cases=%s BEST case=%s fun=%s"%(s,case_list,best["case"] if best else None,best["fun"] if best else None),flush=True)
        with open(OUT/("kkt_milp_cases_s%.2f_%s.json"%(s,"_".join(case_list))),"w") as f:
            f.write(json.dumps({"rows":allrows[-1]},indent=2)+"\n")
