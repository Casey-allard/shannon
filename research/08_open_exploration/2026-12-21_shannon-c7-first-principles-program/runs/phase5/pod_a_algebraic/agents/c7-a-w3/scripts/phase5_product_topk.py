#!/usr/bin/env python3
"""Numerical evidence for the Phase-5 conjecture:
for every d-representation M of C7, prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= 1.
Random realizations + d=1 multi-start minimization of log product.
Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error phase5_product_topk.py
"""
import json, math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
OUT=Path(__file__).resolve().parent.parent/"outputs"; OUT.mkdir(parents=True,exist_ok=True)
rng=np.random.default_rng(20261221)
def rand_fit(q,d,scale):
 n=q*d; M=np.zeros((n,n),dtype=complex)
 for v in range(q): M[v*d:(v+1)*d,v*d:(v+1)*d]=np.eye(d)
 for i in range(q):
  j=(i+1)%q
  M[i*d:(i+1)*d,j*d:(j+1)*d]=scale*(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))
  M[j*d:(j+1)*d,i*d:(i+1)*d]=scale*(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))
 return M
out={"conjecture":"prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= 1 for every d-representation M of C7","random_min_products":{}}
for d in (1,2,3):
 k=(7*d+1)//2
 for scale in (0.01,0.1,0.5):
  vals=[]
  for _ in range(60):
   sv=np.linalg.svd(rand_fit(7,d,scale),compute_uv=False); vals.append(float(np.prod(sv[:k])))
  out["random_min_products"][f"d{d}_k{k}_scale{scale}"]={"min":min(vals),"median":float(np.median(vals)),"max":max(vals),"n":60}
# d=1 optimization (28 real params)
def M1(x):
 M=np.zeros((7,7),complex); np.fill_diagonal(M,1)
 for i in range(7):
  j=(i+1)%7
  M[i,j]=x[2*i]+1j*x[2*i+1]; M[j,i]=x[14+2*i]+1j*x[14+2*i+1]
 return M
def obj1(x):
 sv=np.linalg.svd(M1(x),compute_uv=False); return float(np.sum(np.log(np.maximum(sv[:4],1e-15))))
best=1e9; argbest=None
for t in range(10):
 r=minimize(obj1,rng.normal(0,0.4,28) if t else np.zeros(28),method='L-BFGS-B',options={'maxiter':400,'ftol':1e-14})
 if r.fun<best: best=r.fun; argbest=r.x.tolist()
out["d1_optimization"]={"min_log_product_top4":best,"min_product":math.exp(best),"x_norm_at_min":float(np.linalg.norm(argbest))}
out["status"]="numerical evidence only; not a proof"
(OUT/"phase5_product_topk.json").write_text(json.dumps(out,indent=2)); print(json.dumps(out,indent=2))
