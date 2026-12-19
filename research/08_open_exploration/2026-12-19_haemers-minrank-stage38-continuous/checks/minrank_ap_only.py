#!/usr/bin/env python3
"""Fast alternating-projection tail residuals for C5^2, C7, C7^2 (R and C), no L-BFGS."""
import itertools,json,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent

def graph(q,d):
 pts=np.array(list(itertools.product(range(q),repeat=d))); diff=np.abs(pts[:,None,:]-pts[None,:,:]); dist=np.minimum(diff,q-diff); A=(dist<=1).all(2); np.fill_diagonal(A,False); return A

def ap_tail(A,r,seed,iters=2000,complex_mode=False):
 N=len(A); F=(~A); np.fill_diagonal(F,False); rng=np.random.default_rng(seed)
 M=rng.normal(size=(N,N))+(1j*rng.normal(size=(N,N)) if complex_mode else 0); best=1e9
 for it in range(iters):
  M[F]=0; M[np.diag_indices(N)]=1.0
  try: u,s,vt=np.linalg.svd(M,full_matrices=False)
  except np.linalg.LinAlgError: break
  tail=float(np.sqrt(np.sum(s[r:]**2))); best=min(best,tail)
  if tail<1e-11: break
  M=(u[:,:r]*s[:r])@vt[:r]
 return best

out={}
for name,q,d,rs in [('C5^2',5,2,[5,6,7]),('C7',7,1,[3,4]),('C7^2',7,2,[11,12,13])]:
 A=graph(q,d); out[name]={}
 for cm in [False,True]:
  tag='C' if cm else 'R'; out[name][tag]={}
  for r in rs:
   t=time.time(); vals=[ap_tail(A,r,s,2000,cm) for s in range(40)]
   out[name][tag][str(r)]={'ap_best_tail':min(vals),'ap_median':float(np.median(vals)),'n':40,'seconds':time.time()-t}
   print(name,tag,r,min(vals),time.time()-t,flush=True)
(HERE/'minrank_ap_only_results.json').write_text(json.dumps(out,indent=1)+'\n')
