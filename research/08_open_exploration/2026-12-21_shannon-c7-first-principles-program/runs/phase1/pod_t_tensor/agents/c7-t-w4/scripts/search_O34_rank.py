"""Numerical search for coefficient vectors on the 77-support escape support
diag+O34 giving flattening rank <= 5 (or lower) on all three modes.
Diagnostic only; any numerical hit would need exact rational reconstruction."""
import sys; sys.dont_write_bytecode=True
import os,json
import numpy as np
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
P=7
with open(os.path.join(HERE,'..','outputs','hitting77.json')) as fh: H=json.load(fh)
O=[tuple(t) for t in H['O_max_degeneration_free']]
n=len(O)
def flatten_index(t,left):
    rest=[i for i in range(3) if i not in left]
    i=t[left[0]]; j=t[rest[0]]*P+t[rest[1]]
    return i,j
def build_basis():
    # list over modes of (M0, basis matrices)
    out=[]
    for mode in range(3):
        left=(mode,)
        M0=np.zeros((P,P*P));
        for v in range(P):
            i,j=flatten_index((v,v,v),left); M0[i,j]+=1
        Ms=[]
        for t in O:
            i,j=flatten_index(t,left); M=np.zeros((P,P*P)); M[i,j]=1; Ms.append(M)
        out.append((M0,np.array(Ms)))
    return out
BAS=build_basis()
def obj(c,target=5):
    val=0.0
    for M0,Ms in BAS:
        M=M0+np.tensordot(c,Ms,axes=(0,0))
        s=np.linalg.svd(M,compute_uv=False)
        val+=float((s[target:]**2).sum()/(s**2).sum())
    return val
rng=np.random.default_rng(99)
best=1e9; bestc=None
for trial in range(35):
    x0=rng.normal(size=n)*0.7
    res=minimize(obj,x0,args=(5,),method='L-BFGS-B',options={'maxiter':800,'ftol':1e-15,'gtol':1e-11})
    if res.fun<best:
        best=res.fun; bestc=res.x
        print('trial',trial,'target5 obj',best,flush=True)
        if best<1e-14:
            break
print('best target5',best)
# Also target4 starting from allones and random
def obj4(c):
    return obj(c,4)
for trial in range(15):
    x0=np.ones(n)+rng.normal(size=n)*0.3 if trial==0 else rng.normal(size=n)*0.7
    res=minimize(obj4,x0,method='L-BFGS-B',options={'maxiter':800,'ftol':1e-15,'gtol':1e-11})
    print('target4 trial',trial,'obj',res.fun,flush=True)
out={"best_target5_objective":best,"support":"O34 of F357","note":"numerical diagnostic only"}
with open(os.path.join(HERE,'..','outputs','search_O34_rank.json'),'w') as fh: json.dump(out,fh,indent=1)
