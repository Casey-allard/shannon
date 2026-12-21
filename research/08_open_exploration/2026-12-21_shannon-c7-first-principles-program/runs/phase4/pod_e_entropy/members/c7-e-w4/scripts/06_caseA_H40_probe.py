#!/usr/bin/env python3
"""Case-A (isolated max vertex) face probe at n=2, s=3/5.

Case A reduces the global problem to the 40-vertex graph
H40 = C7^2 \\ N[(0,0)] via  1/m2 = 1 + 1/m_H40,  i.e. m2 = m_H/(1+m_H).
To rule out case A beating the S20 candidate m2*=0.093257070168 one needs
m_H >= m_H* := m2*/(1-m2*) = 0.1028484117.
This script computes:
  - an independent DNN SDP lower bound on m_H40 (max m s.t. P PSD, P<=W_H-mJ);
  - a FISTA numerical upper candidate for m_H40 (20 starts).
Result (lab): DNN lower ~0.10110 < m_H* < FISTA upper ~0.103867, so case A is
NOT ruled out by DNN, but its numeric best m2~0.094094 is worse than the S20
candidate.  This corrects the phase-2 report's over-restricted "case A
infeasible" (that run forced z=0 on all other 48 vertices instead of only the
8 neighbours of (0,0)).
"""
import json, math, warnings
warnings.filterwarnings("ignore")
import numpy as np, cvxpy as cp
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; states=[(i,j) for i in range(7) for j in range(7)]
def inN0(v): return all(x%7 in (0,1,6) for x in v)
H=[v for v in states if not inN0(v)]; assert len(H)==40
def a_of(x,y):
    a=0
    for u,v in zip(x,y):
        d=(u-v)%N
        if d in (1,6): a+=1
        elif d==0: pass
        else: return None
    return a
W=np.zeros((40,40))
for i,x in enumerate(H):
    for j,y in enumerate(H):
        a=a_of(x,y)
        if a is not None: W[i,j]=0.6**a
# DNN SDP: max m s.t. P PSD, P_{ij} <= W_ij - m
P=cp.Variable((40,40),symmetric=True); m=cp.Variable()
prob=cp.Problem(cp.Maximize(m),[P>>0, P <= W - m])
prob.solve(solver='CLARABEL')
m_dual=float(m.value)
# PSD-project P, recompute certified DNN lower bound directly:
# for Q=W-mJ=P+N, N>=0; given P_psd<=? we use dual value as numeric bound
# FISTA numeric upper
def proj(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); ind=np.arange(1,len(v)+1)
    rho=np.nonzero(u-(css-1)/ind>0)[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)
L=float(np.linalg.eigvalsh(W).max())
def fista(p0,iters=12000):
    x=p0.copy(); y=x.copy(); t=1.0
    for it in range(iters):
        xn=proj(y-2*W@y/L); tn=.5*(1+math.sqrt(1+4*t*t))
        if np.dot(y-xn,xn-x)>0: tn=1.0; y=xn.copy()
        else: y=xn+((t-1)/tn)*(xn-x)
        x=xn; t=tn
    return x
rng=np.random.default_rng(0); best=None
for k in range(20):
    p0=rng.dirichlet(np.ones(40)) if k else np.ones(40)/40
    x=fista(p0); val=float(x@W@x)
    if best is None or val<best[0]: best=(val,x)
mH_num,bestx=best
m2_cand=143104/1534511; mH_needed=m2_cand/(1-m2_cand)
out={"H40":H,"DNN_lower_mH":m_dual,"FISTA_upper_mH":mH_num,"FISTA_support":int((bestx>1e-8).sum()),
     "mH_needed_to_rule_out_caseA":mH_needed,"implied_m2_at_FISTA":mH_num/(1+mH_num),
     "caseA_ruled_out_by_DNN":bool(m_dual>mH_needed),"candidate_m2":m2_cand,
     "note":"DNN numeric lower; FISTA numeric upper/lab candidate. Case A not ruled out rigorously (DNN gap)."}
with open(OUT/"caseA_H40_probe.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print({k:v for k,v in out.items() if k!="H40"})
