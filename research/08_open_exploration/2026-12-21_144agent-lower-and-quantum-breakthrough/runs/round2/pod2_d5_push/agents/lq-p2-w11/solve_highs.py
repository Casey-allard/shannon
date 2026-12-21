#!/usr/bin/env python3
"""HiGHS MILP on clique-strengthened covering formulation, with warm start."""
import json, sys, time
import numpy as np
import highspy
from model import build, load

def run(K=3, time_limit=120.0, threads=8, warm=True, tag="v1", mip_abs_gap=1e-6,
        outprefix=None):
    Mx,ub,c,no,nz,active,ncl=build(K,support=True,cliques=True)
    nv=no+nz
    lp=highspy.HighsLp()
    lp.num_col_=nv; lp.num_row_=Mx.shape[0]
    lp.col_cost_=c.astype(np.float64)
    lp.col_lower_=np.zeros(nv); lp.col_upper_=np.ones(nv)
    lp.row_lower_=np.full(Mx.shape[0],-highspy.kHighsInf)
    lp.row_upper_=ub.astype(np.float64)
    kInt=highspy.HighsVarType.kInteger; kCon=highspy.HighsVarType.kContinuous
    lp.integrality_=[kInt if i<no else kCon for i in range(nv)]
    A=Mx.tocsc()
    lp.a_matrix_.format_=highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_=A.indptr.astype(np.int32)
    lp.a_matrix_.index_=A.indices.astype(np.int32)
    lp.a_matrix_.value_=A.data.astype(np.float64)
    h=highspy.Highs()
    h.setOptionValue("output_flag", True)
    h.setOptionValue("log_to_console", True)
    h.setOptionValue("time_limit", float(time_limit))
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", float(mip_abs_gap))
    try:
        h.setOptionValue("threads", int(threads))
    except Exception as e:
        print("threads option:",e)
    h.passModel(lp)
    if warm:
        sol=highspy.HighsSolution()
        x0=np.zeros(nv)
        sol.col_value=x0.tolist()
        # compute row values
        sol.row_value=(A@x0).tolist()
        sol.value_valid=True
        h.setSolution(sol)
    t0=time.time()
    h.run()
    wall=time.time()-t0
    info=h.getInfo()
    sol=h.getSolution()
    st=h.getModelStatus()
    print("STATUS",h.modelStatusToString(st),"wall",round(wall,2),flush=True)
    print("objective",info.objective_function_value,"bound",info.mip_dual_bound,
          "gap",info.mip_gap,"nodes",info.mip_node_count,flush=True)
    out={"K":K,"tag":tag,"time_limit":time_limit,"wall":wall,"status":h.modelStatusToString(st),
         "objective":float(info.objective_function_value),"dual_bound":float(info.mip_dual_bound),
         "gap":float(info.mip_gap),"nodes":int(info.mip_node_count),
         "nvar":nv,"nrow":int(Mx.shape[0]),"nnz":int(Mx.nnz),"no":no,"nz":nz,"clique_rows":ncl}
    if sol.value_valid and len(sol.col_value)==nv:
        x=np.array(sol.col_value)
        ys=x[:no]; zs=x[no:]
        out["selected_outside"]=int((ys>0.5).sum()); out["removed_seed"]=int((zs>0.5).sum())
        out["gain"]=int(round(ys.sum()-zs.sum()))
        out["max_violation_bin"]=float(np.abs(ys-np.round(ys)).max()) if no else 0.0
        if out["selected_outside"]>=0:
            d=np.load(f"pool_K{K}.npz")
            outside=d["outside"]; seed=d["seed"]
            import itertools
            D=5
            def dec(idx):
                o=[0]*D
                for i in range(D-1,-1,-1): o[i]=int(idx%7); idx//=7
                return o
            sel_pts=[dec(q) for q,j in zip(outside.tolist(),ys) if j>0.5]
            sel_seed=[dec(q) for q,j in zip(seed.tolist(),zs) if j<=0.5]
            allpts=sel_seed+sel_pts
            out["candidate_total"]=len(allpts)
            # quick exact pairwise check
            ok=True
            from collections import Counter
            for i in range(len(allpts)):
                for j in range(i):
                    if all(min((a-b)%7,7-(a-b)%7)<=1 for a,b in zip(allpts[i],allpts[j])):
                        ok=False; break
                if not ok: break
            out["independent_check_float"]=ok
            # save candidate points
            out["points"]=allpts
    fn=(outprefix or f"milp_K{K}_{tag}")+".json"
    with open(fn,"w") as f: json.dump(out,f)
    return out

if __name__=="__main__":
    tl=float(sys.argv[1]) if len(sys.argv)>1 else 120.0
    tag=sys.argv[2] if len(sys.argv)>2 else "v1"
    th=int(sys.argv[3]) if len(sys.argv)>3 else 8
    run(K=3,time_limit=tl,threads=th,tag=tag)
