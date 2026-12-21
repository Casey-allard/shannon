#!/usr/bin/env python3
"""Tightened KKT-MILP for n=2, s=3/5: adds the K1 global lower bound
m >= 0.09276517 (valid for all KKT points since m=energy>=global min) and the
incumbent upper bound m <= 0.09325708, plus the Stage-30 linear cuts; runs
HiGHS via highspy with threads and (for case B1a) a warm start from the exact
S20 candidate translated/swapped to the case-B1a gauge.
"""
import sys, os, json, math, time, itertools, warnings
warnings.filterwarnings("ignore")
import numpy as np
from scipy.sparse import csc_matrix
import highspy
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
PH0=HERE.parents[4]/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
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
def build(s,case):
    M=Mmat(s); NV=49; nvars=99; r0=0
    rows=[];cols=[];data=[];lbs=[];ubs=[];r=0
    def addrow(entries,lo,hi):
        nonlocal r
        for col,val in entries: rows.append(r);cols.append(col);data.append(val)
        lbs.append(lo);ubs.append(hi);r+=1
    zfix={}
    if case=="A":
        # CORRECTED: (0,0) isolated => z=0 only on its 8 neighbours, NOT all other vertices;
        # the other 40 vertices form H40.
        zfix[0]=1
        for j in range(1,49):
            if a_of((0,0),states[j]) is not None: zfix[j]=0
    elif case=="B2":
        zfix[0]=1; zfix[zi:=idx[(1,1)]]=1
        for v in [(0,1),(0,6),(1,0),(6,0)]: zfix[idx[v]]=0
    elif case=="B1a":
        zfix[0]=1; zfix[idx[(0,1)]]=1
        for v in [(1,0),(6,0)]: zfix[idx[v]]=0
    elif case=="B1b":
        zfix[0]=1; zfix[idx[(0,1)]]=1; zfix[idx[(1,0)]]=1
    c=np.zeros(nvars); c[49]=1.0
    lb=np.zeros(nvars); ub=np.ones(nvars)
    lb[49]=0.09276517; ub[49]=0.09325708
    for i,v in zfix.items(): lb[50+i]=v; ub[50+i]=v
    addrow([(i,1.0) for i in range(NV)],1.0,1.0)
    for i in range(NV): addrow([(j,float(M[i,j])) for j in range(NV)]+[(49,-1.0)],0.0,np.inf)
    for i in range(NV): addrow([(j,float(M[i,j])) for j in range(NV)]+[(49,-1.0),(50+i,1.0)],-np.inf,1.0)
    for i in range(NV): addrow([(i,1.0),(50+i,-1.0)],-np.inf,0.0)
    for i in range(1,NV): addrow([(i,1.0),(0,-1.0)],-np.inf,0.0)
    for i in range(NV): addrow([(i,1.0),(49,-1.0)],-np.inf,0.0)
    cq=4.0/((1.0+s)**2)
    for i in range(7):
        for j in range(7):
            vs=[idx[((i+di)%7,(j+dj)%7)] for di in (0,1) for dj in (0,1)]
            addrow([(v,1.0) for v in vs]+[(49,-cq)],-np.inf,0.0)
    ce=2.0/(1.0+s)
    for i in range(7):
        for j in range(7):
            u=idx[(i,j)]
            for v in [idx[((i+1)%7,j)],idx[(i,(j+1)%7)]]:
                addrow([(u,1.0),(v,1.0),(49,-ce)],-np.inf,0.0)
    m1=31.0/101.0; cf=1.0/m1
    for i in range(7):
        F=[idx[(i,j)] for j in range(7)]; addrow([(v,1.0) for v in F]+[(49,-cf)],-np.inf,0.0)
    for j in range(7):
        F=[idx[(i,j)] for i in range(7)]; addrow([(v,1.0) for v in F]+[(49,-cf)],-np.inf,0.0)
    if case=="A": addrow([(0,1.0),(49,-1.0)],0.0,0.0)
    A=csc_matrix((np.array(data),(np.array(rows),np.array(cols))),shape=(r,nvars))
    return A,c,lb,ub,np.array(lbs),np.array(ubs)
def warm_B1a():
    with open(PH0/"n2_exact.json") as f: d=json.load(f)
    for o in d["results"]:
        if o["name"]=="n2_s_3over5":
            p=np.zeros(49)
            for i,w in zip(o["support"],o["weights_float"]): p[i]=w
            m=o["m_float"]
    # translate by (-1,-2), then swap coordinates
    p2=np.zeros(49)
    for i,w in enumerate(p):
        if w==0: continue
        a,b=states[i]
        aa=(a-1)%7; bb=(b-2)%7
        v=idx[(bb,aa)]  # swap
        p2[v]=w
    z=(p2>0).astype(float)
    x=np.zeros(99); x[:49]=p2; x[49]=m; x[50:]=z
    return x,p2,m,z
def solve(s,case,threads=4,time_limit=None):
    if time_limit is None: time_limit=float(os.environ.get("MILP_TL","900"))
    A,c,lb,ub,rl,ru=build(s,case)
    lp=highspy.HighsLp(); lp.num_col_=99; lp.num_row_=A.shape[0]
    lp.col_cost_=c.tolist(); lp.col_lower_=lb.tolist(); lp.col_upper_=ub.tolist(); lp.row_lower_=rl.tolist(); lp.row_upper_=ru.tolist()
    lp.a_matrix_.format_=highspy.MatrixFormat.kColwise; lp.a_matrix_.start_=A.indptr.tolist(); lp.a_matrix_.index_=A.indices.tolist(); lp.a_matrix_.value_=A.data.tolist()
    lp.a_matrix_.num_col_=99; lp.a_matrix_.num_row_=A.shape[0]
    lp.integrality_=[highspy.HighsVarType.kInteger if i>=50 else highspy.HighsVarType.kContinuous for i in range(99)]
    h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",threads); h.setOptionValue("mip_rel_gap",1e-9); h.setOptionValue("time_limit",time_limit)
    h.passModel(lp)
    if case=="B1a":
        x,warmp,m,z=warm_B1a()
        sol=highspy.HighsSolution(); sol.col_value=x.tolist()
        st=h.setSolution(sol)
    t0=time.time(); h.run(); dt=time.time()-t0
    info=h.getInfo(); sol=h.getSolution(); st=h.getModelStatus()
    out={"s":s,"case":case,"status":str(st),"time_s":dt,"mip_gap":getattr(info,"mip_gap",None),
         "objective":float(info.objective_function_value) if info.primal_solution_status>0 else None,
         "dual_bound":float(info.mip_dual_bound) if hasattr(info,"mip_dual_bound") else None}
    if info.primal_solution_status>0:
        xv=np.array(sol.col_value); out["m"]=float(xv[49]); out["support"]=np.nonzero(xv[50:]>0.5)[0].tolist()
    return out
if __name__=="__main__":
    print("WARM CHECK",flush=True)
    x,_,_,_=warm_B1a(); print("warm p sum",x[:49].sum(),"m",x[49],"support size",int((x[:49]>0).sum()),flush=True)
    res=[]
    for case in sys.argv[1:]:
        r=solve(0.6,case); res.append(r); print("s=0.6 case=%s status=%s obj=%s dual=%s gap=%s t=%.1f support=%s"%(case,r["status"],r["objective"],r.get("dual_bound"),r["mip_gap"],r["time_s"],r.get("support")),flush=True)
    with open(OUT/("milp_tight_%s.json"%("_".join(sys.argv[1:]))),"w") as f: f.write(json.dumps({"rows":res},indent=2)+"\n")
