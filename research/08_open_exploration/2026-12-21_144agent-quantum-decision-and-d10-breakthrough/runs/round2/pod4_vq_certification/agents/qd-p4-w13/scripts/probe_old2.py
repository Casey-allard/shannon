#!/opt/homebrew/opt/python@3.15/bin/python3
import importlib.util
from pathlib import Path
import numpy as np
ROOT=Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
OLDP=ROOT/"research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py"
spec=importlib.util.spec_from_file_location("old",str(OLDP)); OLD=importlib.util.module_from_spec(spec); spec.loader.exec_module(OLD)
m=11; par=OLD.build_parameterization(m); nold=par["npar"]
N=49; VI=OLD.VERT_INDEX
QIDX=[VI[v] for v in [(0,0),(0,1),(1,0),(1,1)]]
def tau(msgs,verts): return OLD.tval_dense(msgs,verts,par)
v=0
def sumcat(msgs, vv=v):
    out=np.zeros(nold,complex)
    for p in range(N):
        for u in QIDX:
            out+=tau(msgs,(p,u,vv))
    return out
T00=sumcat((0,0,0)); T_i0=sumcat((0,0,1)); T_ij=sumcat((0,1,1)); T_dist=sumcat((0,2,1))
expr=T_i0+T_ij+(m-2)*T_dist
per=T_i0+(m-1)*T_i0  # code c0+(m-1)c1 where c0=(0,0,0), c1=(0,0,1)
print("T_i0 == T_ij?",np.max(np.abs(T_i0-T_ij)), "T_dist norm",np.max(np.abs(T_dist)), "T00 vs",np.max(np.abs(T00-T_i0)))
print("expr vs T_i0+(m-1)T_ij",np.max(np.abs(expr-(T_i0+(m-1)*T_ij))))
print("expr vs T_i0+(m-1)T00",np.max(np.abs(expr-(T_i0+(m-1)*T00))))
print("expr vs T_i0+(m-1)*0.5*(T_i0+T_ij)",np.max(np.abs(expr-(T_i0+(m-1)*0.5*(T_i0+T_ij)))))
# Look at which parameters contribute to T_i0, T_ij, T_dist, T00
for nm,arr in [("T00",T00),("T_i0",T_i0),("T_ij",T_ij),("T_dist",T_dist)]:
    nz=np.flatnonzero(np.abs(arr)>1e-9); print(nm,"nnz",len(nz),"idx",nz[:20], "vals",arr[nz][:8])
