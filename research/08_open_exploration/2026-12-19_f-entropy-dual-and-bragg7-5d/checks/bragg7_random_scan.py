#!/usr/bin/env python3
"""Random 7D 3I+S sweep: diag=3, one zero per row, other five entries +-1."""
from __future__ import annotations
import json,time
from pathlib import Path
import numpy as np
from multiprocessing import Pool
HERE=Path(__file__).resolve().parent
OUT=HERE/'bragg7_random_scan_results.json'

def connected(B):
 n=7; seen={0}; st=[0]; adj=[[] for _ in range(n)]
 for i in range(n):
  for j in range(n):
   if i!=j and B[i,j]!=0: adj[i].append(j); adj[j].append(i)
 while st:
  v=st.pop()
  for w in adj[v]:
   if w not in seen: seen.add(w); st.append(w)
 return len(seen)==n

def rmin(B):
 det0=int(round(float(np.linalg.det(B))))
 if det0==0: return None
 ad=np.rint(det0*np.linalg.inv(B.astype(float))).astype(np.int64)
 if not np.array_equal(B@ad,det0*np.eye(7,dtype=int)): return None
 D=abs(det0); ad=ad if det0>0 else -ad
 if D%7==0: return None
 gens=[ad[:,j]%D for j in range(7)]
 q=[tuple(np.zeros(7,dtype=np.int64))]; seen=set(q); h=0
 while h<len(q):
  c=np.asarray(q[h]); h+=1
  for g in gens:
   nx=(c+g)%D; key=tuple(int(x) for x in nx)
   if key not in seen: seen.add(key); q.append(key)
 if len(q)!=D: return None
 Q=np.asarray(q); p=7*Q.astype(float)/D; p=p[np.any(Q!=0,axis=1)]
 return float(np.min(np.max(np.minimum(p,7-p),axis=1)))

def work(seed_n):
 seed,n=seed_n; rng=np.random.default_rng(seed); best=[]; acc=0
 for t in range(n):
  B=3*np.eye(7,dtype=int)
  for i in range(7):
   js=[j for j in range(7) if j!=i]; z=int(rng.choice(js)); signs=rng.choice([-1,1],size=5)
   for jj,v in zip([j for j in js if j!=z],signs): B[i,jj]=int(v)
  det=int(round(float(np.linalg.det(B))))
  if not (3900<=abs(det)<=4400) or abs(det)%7==0: continue
  acc+=1; rr=rmin(B)
  if rr is None: continue
  best.append((rr,det,B.tolist(),connected(B)))
  if len(best)>30: best.sort(key=lambda x:-x[0]); best=best[:30]
 return acc,best

def main():
 nprod=24; batch=50000; t0=time.time(); allbest=[]; acc=0
 with Pool(32) as pool:
  for k,(a,b) in enumerate(pool.imap_unordered(work,[(1234000+i,batch) for i in range(nprod)])):
   acc+=a; allbest+=b
   if k%4==0: print('batch',k,'acc',acc,flush=True)
 allbest.sort(key=lambda x:-x[0]); allbest=allbest[:50]
 out={'samples':nprod*batch,'accepted':acc,'top':[{'r_min':r,'det':d,'B':B,'connected':c} for r,d,B,c in allbest],'seconds':time.time()-t0}
 OUT.write_text(json.dumps(out,indent=1)+'\n'); print('DONE',acc,time.time()-t0,[(round(r,5),d,c) for r,d,B,c in allbest[:10]],flush=True)
if __name__=='__main__': main()
