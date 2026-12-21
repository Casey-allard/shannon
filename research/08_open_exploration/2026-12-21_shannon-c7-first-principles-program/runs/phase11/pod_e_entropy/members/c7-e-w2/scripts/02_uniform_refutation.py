"""Phase 11 refutation: uniform distribution on u1 face gives negative M_bin."""
import json, math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
def hbin(t): return 0.0 if t<=0 or t>=1 else -t*ln(t)-(1-t)*ln(1-t)
Lam=2*u/(1+2*u); shift1=Lam*ln(1/u)
rows=[]
for n in range(1,9):
    r=theta**n/7**n; M=hbin(r)-n*shift1
    rows.append({"kind":"uniform","n":n,"r":r,"h_bin_r":hbin(r),"Lambda":Lam,"shift_nLambda_ln1_u":n*shift1,
                 "M_bin":M,"c_bin":M/n,"M_bin_le_0":M<=0})
out={"u1":u,"theta":theta,"Lambda_uniform":Lam,"rows":rows,
     "negative_ns":[r["n"] for r in rows if r["M_bin"]<=0],
     "min_M_bin":min(rows,key=lambda r:r["M_bin"]),
     "note":"All uniform distributions are global minimizers at s=u1 with m=theta^{-n}; h_bin(r) with r=theta^n/7^n. Negative M_bin for n>=2 refutes the Gibbs-coupling target for all c>0 (indeed c=0)."}
(OUT/"02_uniform_refutation.json").write_text(json.dumps(out,indent=2))
for r in rows: print("n=%d r=%.8f M=%.9f c=%.9f"%(r["n"],r["r"],r["M_bin"],r["c_bin"]))
