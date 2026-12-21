#!/opt/homebrew/opt/python@3.15/bin/python3
import importlib.util, sys
from pathlib import Path
import numpy as np
ROOT=Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
OLD_PATH=ROOT/"research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py"
spec=importlib.util.spec_from_file_location("old_npa2_sdp",str(OLD_PATH)); OLD=importlib.util.module_from_spec(spec); spec.loader.exec_module(OLD)
m=11; par=OLD.build_parameterization(m); nold=par["npar"]; print("nold",nold)
VERT=OLD.VERTICES; VI=OLD.VERT_INDEX; N=49
QVERTS=[(0,0),(0,1),(1,0),(1,1)]; QIDX=[VI[v] for v in QVERTS]
def tau(msgs,verts):
    return OLD.tval_dense(msgs,verts,par)
def coeff(f):
    # evaluate f on each basis param by linearity: return dense vector
    return f()
# cH2 etc from build_old_functionals-like formulas
# build Q0 term sums directly
def sum_cHA1(catj,j):
    out=np.zeros(nold,complex)
    for p in range(N):
        for u in QIDX:
            out += tau((0,0,j),(p,u,QIDX[0]) if False else (p,u,0))
    return out
# test for fixed v = 0 and v = (2,3)
for v in [0, 10, 24]:
    # cHA1_rel[catj, v]
    c0=np.zeros(nold,complex); c1=np.zeros(nold,complex)
    for p in range(N):
        for u in QIDX:
            c0 += tau((0,0,0),(p,u,v))
            c1 += tau((0,0,1),(p,u,v))
    for j in [0,1,2,5]:
        # tau(H V_Q A_{j,v}) = sum_p sum_i sum_u tau(A_0^p A_i^u A_j^v)
        expr=np.zeros(nold,complex)
        for p in range(N):
            for i in range(m):
                for u in QIDX:
                    expr += tau((0,i,j),(p,u,v))
        pred = c0 if j==0 else (m-1)*c1  # if independent of j: cat0 if j=0 else (m-1)cat1
        if j==0: pred=c0.copy()
        else: pred=(m-1)*c1
        print("v",v,"j",j,"max|expr-pred|",np.max(np.abs(expr-pred)), "expr vs c0+(m-1)c1", np.max(np.abs(expr-(c0+(m-1)*c1))))
    # also tau(A_{j,v} H V_Q)
    cAH0=np.zeros(nold,complex); cAH1=np.zeros(nold,complex)
    for j,c in [(0,cAH0),(1,cAH1)]:
        pass
