#!/usr/bin/env python3
"""Post-hoc analysis of the saved exact DP cost table."""
import json, os, sys
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.normpath(os.path.join(HERE,"..","outputs"))
N=21; M=7721; NMASK=1<<N
dp=np.fromfile(os.path.join(OUT,"dp_f64.bin"),dtype=np.float64)
cost=np.memmap(os.path.join(OUT,"costs_f64.bin"),dtype=np.float64,mode="r",shape=(NMASK,N))
with open(os.path.join(OUT,"data_meta.json")) as f: meta=json.load(f)
target=meta["target"]
full=NMASK-1
opt=float(dp[full])
print("opt total",repr(opt),"Rphi",repr(opt-target))
def order_cost(order):
    s=0.0; mask=0
    for j in order:
        s+=float(cost[mask,j]); mask|=1<<j
    return s
identity_total=order_cost(list(range(N)))
heur=[0,1,2,3,4,5,6,7,20,11,18,8,19,9,16,12,17,10,13,15,14]
w2opt=[0,1,2,3,4,5,6,7,8,9,12,13,15,18,10,11,14,16,17,19,20]
res={"n":N,"D":M,"states":NMASK,"target":target,
     "dp_opt_total":opt,"dp_opt_Rphi":opt-target,
     "identity_total_from_table":identity_total,"identity_Rphi_from_table":identity_total-target,
     "dp_opt_minus_identity":opt-identity_total,
     "heuristic_order":heur,"heuristic_total":order_cost(heur),"heuristic_minus_opt":order_cost(heur)-opt,
     "w2_order":w2opt,"w2_order_total":order_cost(w2opt),"w2_minus_opt":order_cost(w2opt)-opt}
print("identity from table",identity_total,"diff opt-id",opt-identity_total)
print("heuristic diff",order_cost(heur)-opt)
print("w2 diff",order_cost(w2opt)-opt)
# Tight edge statistics, minimal positive slack
minpos=np.inf; minpos_info=None; tight1=0; tight2=0; nedge=0
allmask=np.arange(NMASK,dtype=np.int32)
for j in range(N):
    src=allmask[((allmask>>j)&1)==0]
    dst=src|(1<<j)
    slack=dp[src]+np.asarray(cost[src,j],dtype=np.float64)-dp[dst]
    nedge+=len(src)
    t1=slack<=1e-11
    tight1+=int(t1.sum())
    tight2+=int((slack<=1e-13).sum())
    pos=slack[slack>1e-11]
    if len(pos):
        k=int(np.argmin(pos)); # find global index
        idx=int(np.flatnonzero(slack>1e-11)[k])
        if pos[k]<minpos:
            minpos=float(pos[k]); minpos_info={"mask":int(src[idx]),"j":j,"slack":minpos}
res.update({"edges":nedge,"tight_edges_1e-11":tight1,"tight_edges_1e-13":tight2,
            "min_positive_slack_gt1e-11":minpos,"min_positive_slack_info":minpos_info})
print("tight_edges_1e-11",tight1,"tight_edges_1e-13",tight2,"min positive slack",minpos,minpos_info)
# verify identity is optimal up to fp and count near values: distribution of dp values at full? not applicable.
# Check dp consistency by rank? verify dp monotone along zero-cost edges?
with open(os.path.join(OUT,"07_dp_analysis.json"),"w") as f: json.dump(res,f,indent=1)
print("WROTE 07_dp_analysis.json")
