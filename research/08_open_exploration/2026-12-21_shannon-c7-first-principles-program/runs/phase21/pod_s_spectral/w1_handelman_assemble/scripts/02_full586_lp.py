"""02_full586_lp.py -- assemble FULL 586-orbit degree<=3 Handelman evaluation
matrix using w4 orbit member data (read-only) and solve LP c>=0, A c=b,
b=L_C0*(p) at positive affine face samples. Also holds out test points."""
import base64,gzip,json,itertools,math,os,sys,time
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import null_space
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); sys.path.insert(0,HERE)
import q_lib as q, jfull_lib as jf
P=7; N=343; U1=jf.U1; TH=jf.TH; M=jf.M
P21='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase21/pod_s_spectral/w4_orbit_assembly/outputs'
C0=0.404881748688
def load_orbits():
 meta=json.load(open(os.path.join(P21,'orbits_degree0123_reps_sizes.json')))
 with gzip.open(os.path.join(P21,'orbits_degree0123_members.json.gz'),'rt') as f: mem=json.load(f)
 idx={}; oids={}; gid=0
 for d in range(4):
  lengths=mem['degrees'][str(d)]['lengths']; arr=np.frombuffer(base64.b64decode(mem['degrees'][str(d)]['b64']),dtype='<u4')
  oids[d]=np.repeat(np.arange(gid,gid+len(lengths),dtype=np.int64),lengths)
  if d==3:
   a=arr//(N*N); rem=arr%(N*N); b=rem//N; c=rem%N; idx[d]=(a.astype(np.uint16),b.astype(np.uint16),c.astype(np.uint16))
  elif d==2:
   a=arr//N; b=arr%N; idx[d]=(a.astype(np.uint16),b.astype(np.uint16))
  gid+=len(lengths)
 return meta,idx,oids
def eval_orbits(Pmat,idx,oids):
 m=Pmat.shape[0]; out=np.zeros((m,586),dtype=np.float64); out[:,0]=1.0; out[:,1]=Pmat.sum(axis=1)
 a,b=idx[2]; vals=Pmat[:,a]*Pmat[:,b]
 for r in range(m): out[r,2:22]=np.bincount(oids[2]-2,weights=vals[r],minlength=20)
 a,b,c=idx[3]
 for r in range(m):
  vals=Pmat[r,a]*Pmat[r,b]; vals*=Pmat[r,c]
  out[r,22:]=np.bincount(oids[3]-22,weights=vals,minlength=564)
 return out
def face_basis():
 xs=list(itertools.product(range(7),repeat=3)); Bset=[0,1,2,5,6]; rows=[]
 for xi in itertools.product(Bset,repeat=3):
  if not any(xi): continue
  first=next(v for v in xi if v!=0)
  if first in (5,6): continue
  ang=[2*math.pi*sum(xi[k]*x[k] for k in range(3))/7 for x in xs]
  rows.append([math.cos(a) for a in ang]); rows.append([math.sin(a) for a in ang])
 Aeq=np.vstack([np.ones(343),np.array(rows)]); B=null_space(Aeq)
 return B
def sample_points(B,Mpts,rng):
 pts=[]
 for i in range(Mpts):
  z=rng.standard_normal(B.shape[1]); dz=B@z; mn=dz.min(); u=1/343
  target_min=1e-5 if i%3 else 1e-4
  alpha=(target_min-u)/mn if mn<0 else 0.05/max(dz.max(),1e-12)
  p=u+alpha*dz
  if p.min()<0: p=np.maximum(p,0); p/=p.sum()
  pts.append(p)
 return np.array(pts)
def main():
 t=time.time(); meta,idx,oids=load_orbits(); print('loaded orbits counts',meta['counts'],'time',time.time()-t,flush=True)
 B=face_basis(); rng=np.random.default_rng(20261221); Mtr=180; Mte=40
 Ptr=sample_points(B,Mtr,rng); Pte=sample_points(B,Mte,rng); Pmat=np.vstack([Ptr,Pte])
 t=time.time(); A=eval_orbits(Pmat,idx,oids); print('A',A.shape,'time',time.time()-t,flush=True)
 Atr=A[:Mtr]; Ate=A[Mtr:]; btr=np.array([q.Q3(p,C0)['Q_over_m2'] for p in Ptr]); bte=np.array([q.Q3(p,C0)['Q_over_m2'] for p in Pte])
 sv=np.linalg.svd(Atr,compute_uv=False); rank=int(np.sum(sv>sv[0]*1e-10)); print('sv',sv[0],sv[-1],'rank',rank,'time',time.time()-t,flush=True)
 # LP feasibility
 t2=time.time(); res=linprog(np.zeros(586),A_eq=Atr,b_eq=btr,bounds=[(0,None)]*586,method='highs')
 print('LP status',res.status,res.message,'time',time.time()-t2,flush=True)
 out={'C0star':C0,'source_orbits':'w4 orbits_degree0123_members.json.gz (read-only)','M_train':Mtr,'M_test':Mte,'rank_train':rank,'sv_max':float(sv[0]),'sv_min':float(sv[-1]),'LP':{'success':bool(res.success),'status':int(res.status),'message':str(res.message)}}
 if res.success:
  c=res.x; rtr=float(np.max(np.abs(Atr@c-btr))); rte=float(np.max(np.abs(Ate@c-bte)))
  out['candidate']={'train_max_resid':rtr,'test_max_resid':rte,'nonzero':int(np.sum(c>1e-10)),'c_max':float(c.max()),'c_min':float(c.min())}
  out['c']=c.tolist(); print('FEASIBLE',out['candidate'],flush=True)
  # reconstruct rational simple
  from fractions import Fraction
  cr=np.array([float(Fraction(float(x)).limit_denominator(1000000)) for x in c]); out['rational']={'test_max_resid':float(np.max(np.abs(Ate@cr-bte))),'train_max_resid':float(np.max(np.abs(Atr@cr-btr)))}
  print('rational',out['rational'],flush=True)
 else:
  # Farkas dual: for A c=b,c>=0 infeasible, y with A^T y >=0 and b^T y <0 (or sign)
  # solve LP maximize y^T b s.t A^T y <=0, |y|<=1? Try scipy linprog directly: vars y, constraints A^T y >=0? derive.
  # Farkas: exists y s.t. A^T y >=0, b^T y <0. Minimize b^T y s.t. A^T y >=0, -1<=y<=1
  try:
   r2=linprog(btr,A_ub=-Atr.T,b_ub=np.zeros(586),bounds=[(-1,1)]*Mtr,method='highs')
   out['farkas']={'success':bool(r2.success),'status':int(r2.status),'min_bTy':float(r2.fun) if r2.success else None,'y_norm':float(np.linalg.norm(r2.x)) if r2.success else None,'min_ATy':float(np.min(Atr.T@r2.x)) if r2.success else None}
   out['farkas_y']=r2.x.tolist(); print('farkas',out['farkas'],flush=True)
  except Exception as e: out['farkas_error']=str(e)
 out['seconds']=round(time.time()-t,2)
 with open(os.path.join(OUT,'02_full586_lp.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote')
if __name__=='__main__': main()
