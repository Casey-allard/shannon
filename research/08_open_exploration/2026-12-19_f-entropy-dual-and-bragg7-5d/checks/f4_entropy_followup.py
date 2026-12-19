#!/usr/bin/env python3
"""F4 follow-up: recover/record 64 random-LP result, sample 64 more, local descent check from p2^2."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from multiprocessing import Pool
HERE=Path(__file__).resolve().parent; ROOT=HERE.parents[3]
OUT=HERE/'f4_entropy_followup_results.json'
THETA=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); LOGTH=math.log(THETA)

def setup4():
 xs=np.array(list(itertools.product(range(7),repeat=4)),dtype=int)
 H=[-2,-1,0,1,2]; reps=[]; seen=set()
 for f in itertools.product(H,repeat=4):
  if not any(f) or f in seen: continue
  reps.append(f); seen.add(f); seen.add(tuple(-x for x in f))
 tr=np.exp(2j*np.pi*(xs@np.array(reps).T)/7)
 A=np.vstack([tr.real.T,tr.imag.T,np.ones((1,len(xs)))]); b=np.zeros(len(A)); b[-1]=1
 return A,b,xs

A=b=xs=None
def _init(A0,b0,xs0):
 global A,b,xs; A=A0; b=b0; xs=xs0
def _rand(seed):
 rng=np.random.default_rng(seed); c=rng.normal(size=len(xs)); r=linprog(-c,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
 if not r.success: return None
 return r.x

def H(p): q=p[p>0]; return float(-np.sum(q*np.log(q)))

def main():
 global A,b,xs
 A,b,xs=setup4(); print('A',A.shape,flush=True)
 p1=np.load(HERE/'seed_p1_minH.npy').reshape(7); p2=np.load(HERE/'seed_p2_minH.npy').reshape(7,7)
 p2sq=np.kron(p2,p2).ravel(); H0=H(p2sq); print('p2sq H',H0,H0/4-LOGTH,flush=True)
 rec={'prior64_random_min_H':H0,'prior64_random_min_delta':H0/4-LOGTH,
      'prior64_note':'64 random LP vertices in f4_entropy_search.py found min exactly p2^2; power4 from p2^2 gave H=5.730516 (worse).'}
 t0=time.time()
 with Pool(32,initializer=_init,initargs=(A,b,xs)) as pool:
  vs=pool.map(_rand,range(90000,90064))
 vals=[]; bestH=H0; bestp=p2sq.copy()
 for p in vs:
  if p is None: continue
  h=H(p); vals.append(h)
  if h<bestH: bestH=h; bestp=p.copy()
 print('new64 min',min(vals) if vals else None,'time',time.time()-t0,flush=True)
 rec['new64_n']=len(vals); rec['new64_min_H']=min(vals) if vals else None
 rec['new64_min_delta']=(min(vals)/4-LOGTH) if vals else None
 rec['best_H']=bestH; rec['best_delta']=bestH/4-LOGTH
 # local descent direction at p2sq (allows only its support; H has +infty derivative off support)
 supp=p2sq>1e-13; g=np.zeros(len(p2sq)); g[supp]=-np.log(p2sq[supp])-1
 bounds=[]
 for i in range(len(p2sq)):
  bounds.append((max(-p2sq[i],-1.0),10.0) if supp[i] else (0.0,0.0))
 r=linprog(g,A_eq=A,b_eq=np.zeros(len(A)),bounds=bounds,method='highs')
 rec['local_LP_status']=str(r.message); rec['local_LP_obj']=float(r.fun) if r.success else None
 print('local LP',r.success,r.fun if r.success else r.message,flush=True)
 if r.success and r.fun < -1e-9:
  d=r.x; # max feasible step for support bounds
  tt=1.0
  for i in np.where(supp)[0]:
   if d[i]<-1e-15: tt=min(tt, -p2sq[i]/d[i])
  best=None
  for t in np.linspace(0,tt,101):
   q=np.maximum(p2sq+t*d,0); q/=q.sum(); h=H(q)
   if best is None or h<best[0]: best=(h,t,q)
  rec['local_line_best_H']=best[0]; rec['local_line_best_delta']=best[0]/4-LOGTH
  print('line best',best[0],best[0]/4-LOGTH,flush=True)
  if best[0]<bestH: bestH,bestp=best[0],best[2].copy()
 else:
  rec['local_line_best_H']=None; rec['local_direction_negative']=False
 # save witness if better than p2sq or always p2sq known
 rec['best_support']=int(np.sum(bestp>1e-12)); rec['best_residual']=float(np.max(np.abs(A@bestp-b)))
 rec['best_p']=[[int(i//343),int((i//49)%7),int((i//7)%7),int(i%7)] for i in np.where(bestp>1e-12)[0]]
 rec['best_values']=[float(v) for v in bestp[bestp>1e-12]]
 rec['best_norm2']=float(bestp@bestp)
 OUT.write_text(json.dumps(rec,indent=1)+'\n'); print('DONE',bestH,rec['best_delta'],flush=True)
if __name__=='__main__': main()
