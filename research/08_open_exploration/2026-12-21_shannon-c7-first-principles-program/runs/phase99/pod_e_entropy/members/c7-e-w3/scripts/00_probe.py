import sys, time, json
from pathlib import Path
import numpy as np
BASE = Path(__file__).resolve().parents[6]  # program dir?
# find P95 outputs relative
here = Path(__file__).resolve()
prog = here.parents[6] if False else None
for cand in here.parents:
    if (cand/"phase95/pod_e_entropy/members/c7-e-w1/outputs").exists():
        prog = cand; break
print("prog", prog)
P95 = prog/"phase95/pod_e_entropy/members/c7-e-w1/outputs"
P95s = prog/"phase95/pod_e_entropy/members/c7-e-w1/scripts"
sys.path.insert(0, str(P95s))
import numpy as np
R = np.load(P95/"spectrum_n21_Rphi.npy")
print("size", R.size, R.dtype)
R0 = float(R[0]); print("R0", repr(R0))
K21 = [[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],
[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],
[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],
[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],
[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],
[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],
[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
K = np.array(K21, dtype=np.int64)%7
def encode(V):
    out = np.zeros(len(V), dtype=np.int64); mul=1
    for j in range(V.shape[1]):
        out += V[:,j]*mul; mul*=7
    return out
tstar = np.array([0,0,3,0,0,6,0], dtype=np.int64)
codes = {}
for c in range(7):
    codes[c] = int(encode((c*tstar %7)[None,:])[0])
print("codes c*t*:", codes)
vals = {c: float(R[codes[c]]) for c in range(7)}
for c in range(7): print("r(%d t*)"%c, repr(vals[c]), "diff", vals[c]-R0)
# below R0
below = np.flatnonzero(R < R0-1e-14)
print("num below", len(below), below[:10])
print("argmin", int(np.argmin(R)), float(R.min()), "delta", R0-float(R.min()))
above = R[R>R0+1e-13]
print("loss_min", float(above.min()-R0), "at", int(np.argmin(np.where(R>R0+1e-13,R,np.inf))))
# check counts
print("counts R==R0", int((np.abs(R-R0)<1e-12).sum()), "num high", int((R>R0+1e-12).sum()))
print("min high coset code", int(np.argmin(np.where(R>R0+1e-13,R,np.inf))))
