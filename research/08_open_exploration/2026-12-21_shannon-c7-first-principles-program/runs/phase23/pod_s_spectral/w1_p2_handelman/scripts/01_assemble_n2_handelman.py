"""01_assemble_n2_handelman.py -- n=2 degree-d orbit-sum Handelman LP.
Group G2=F7^2 translations x signed coord perms order392. Orbit counts
deg0..4 [1,1,10,73,808]. Solve c>=0, A c=b on random positive P2 face points.
"""
import itertools,json,math,os,sys,time
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import null_space
from fractions import Fraction
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); sys.path.insert(0,HERE)
import q2_lib as q
P=7; N=49; C0=q.C0
def group_maps():
 pts=list(itertools.product(range(P),repeat=2)); idx={x:i for i,x in enumerate(pts)}; maps=[]
 for perm in [(0,1),(1,0)]:
  for sg in [(1,1),(1,-1),(-1,1),(-1,-1)]:
   lin=np.array([idx[(sg[0]*pts[i][perm[0]]%P, sg[1]*pts[i][perm[1]]%P)] for i in range(N)],dtype=np.int16)
   for t in pts:
    maps.append(np.array([idx[((pts[int(lin[i])][0]+t[0])%P,(pts[int(lin[i])][1]+t[1])%P)] for i in range(N)],dtype=np.int16))
 return pts,np.array(maps,dtype=np.int16)
def all_multisets(d):
 if d==0: return [()]
 if d==1: return [(i,) for i in range(N)]
 if d==2: return [(i,j) for i in range(N) for j in range(i,N)]
 if d==3: return [(i,j,k) for i in range(N) for j in range(i,N) for k in range(j,N)]
 if d==4: return [(i,j,k,l) for i in range(N) for j in range(i,N) for k in range(j,N) for l in range(k,N)]
def orbits_deg(d,maps):
 if d==0: return [(0,)],np.array([0]),np.array([1],dtype=int)
 if d==1:
  arr=np.array([(i,) for i in range(N)],dtype=np.int64); oid=np.zeros(N,dtype=int); return [(0,)],oid,np.array([N])
 # use unseen tuples; generate orbit by all maps
 if d<=2: ms=all_multisets(d)
 else: ms=all_multisets(d)
 unseen=set(ms); reps=[]; mlist=[]; oids=[]
 oid=0
 while unseen:
  a=next(iter(unseen)); arr=np.array(a,dtype=np.int64); cols=maps[:,arr].T if False else None
  # apply all maps: mapped coords shape (group,d)
  mapped=np.stack([maps[:,int(x)] for x in a],axis=1) # G x d
  mapped.sort(axis=1); codes=np.zeros(len(maps),dtype=np.int64)
  for j in range(d): codes=codes*N+mapped[:,j]
  uc=np.unique(codes)
  orb=set()
  for code in uc.tolist():
   t=code; vals=[]
   for _ in range(d): vals.append(t%N); t//=N
   orb.add(tuple(reversed(vals)))
  reps.append(a); mlist.extend(sorted(orb)); oids.extend([oid]*len(orb)); unseen-=orb; oid+=1
 return reps,np.array(oids,dtype=int),np.array(mlist,dtype=np.int64)
def face_basis():
 xs=list(itertools.product(range(7),repeat=2)); Bset=[0,1,2,5,6]; rows=[]
 for xi in itertools.product(Bset,repeat=2):
  if not any(xi): continue
  first=next(v for v in xi if v!=0)
  if first in (5,6): continue
  ang=[2*math.pi*sum(xi[k]*x[k] for k in range(2))/7 for x in xs]
  rows.append([math.cos(a) for a in ang]); rows.append([math.sin(a) for a in ang])
 Aeq=np.vstack([np.ones(49),np.array(rows)]); beq=np.zeros(Aeq.shape[0]); beq[0]=1.0; B=null_space(Aeq)
 return Aeq,beq,B
def eval_orbits(Pmat,orbdata):
 M=Pmat.shape[0]; cols=[np.ones(M),Pmat.sum(axis=1)]; # deg0, deg1
 for d in [2,3,4]:
  if d not in orbdata: continue
  idxs,oids=orbdata[d]; # idxs shape (len,d), oids len
  vals=np.ones((M,len(idxs)))
  for j in range(d): vals*=Pmat[:,idxs[:,j]]
  # degrees have separate orbit ids starting0 for that degree
  for r in range(M):
   bc=np.bincount(oids,weights=vals[r],minlength=oids.max()+1)
   cols.append(bc if d==2 else None) if False else None
  # store by building separately
  cols_by=[]
  for r in range(M): cols_by.append(np.bincount(oids,weights=vals[r],minlength=oids.max()+1))
  cols.extend([np.array([cols_by[r][k] for r in range(M)]) for k in range(len(set(oids)))])
 return np.array(cols).T
def main():
 dmax=int(sys.argv[1]) if len(sys.argv)>1 else 3
 t0=time.time(); pts,maps=group_maps(); print('group maps',maps.shape,flush=True)
 orbdata={}; meta={}
 for d in [2,3,4]:
  if d>dmax: continue
  reps,oids,mlist=orbits_deg(d,maps); print('d',d,'orbits',len(set(oids)),'raw',len(oids),flush=True)
  idxs=np.array(mlist,dtype=np.int64)
  orbdata[d]=(idxs,oids); meta[d]={'n_orbits':int(len(set(oids))),'raw_members':int(len(oids))}
 Aeq,beq,B=face_basis(); print('face B',B.shape,flush=True)
 rng=np.random.default_rng(20261223); Mtr=300; Mte=120
 def sample(M):
  P=[]; u=1/49
  for i in range(M):
   z=rng.standard_normal(B.shape[1]); dz=B@z; mn=dz.min()
   target=1e-5 if i%3 else 1e-4; alpha=(target-u)/mn if mn<0 else 0.05/max(dz.max(),1e-12)
   p=u+alpha*dz
   if p.min()<0: p=np.maximum(p,0); p/=p.sum()
   P.append(p)
  return np.array(P)
 Ptr=sample(Mtr); Pte=sample(Mte); Pall=np.vstack([Ptr,Pte])
 t=time.time(); A=eval_orbits(Pall,orbdata); print('A',A.shape,'eval time',time.time()-t,flush=True)
 Atr=A[:Mtr]; Ate=A[Mtr:]; btr=np.array([q.Lval(p) for p in Ptr]); bte=np.array([q.Lval(p) for p in Pte])
 np.savez(os.path.join(OUT,f'n2_d{dmax}_data.npz'),A=A,b=np.r_[btr,bte]); sv=np.linalg.svd(Atr,compute_uv=False); rank=int(np.sum(sv>sv[0]*1e-10)); print('rank',rank,'sv',sv[0],sv[-1],flush=True)
 t=time.time(); res=linprog(np.zeros(A.shape[1]),A_eq=Atr,b_eq=btr,bounds=[(0,None)]*A.shape[1],method='highs'); print('LP',res.status,res.message,'time',time.time()-t,flush=True)
 out={'dmax':dmax,'C0star':C0,'orbit_meta':meta,'n_cols':int(A.shape[1]),'M_train':Mtr,'M_test':Mte,'rank_train':rank,'sv_max':float(sv[0]),'sv_min':float(sv[-1]),'LP':{'success':bool(res.success),'status':int(res.status),'message':str(res.message)}}
 if res.success:
  c=res.x; rtr=float(np.max(np.abs(Atr@c-btr))); rte=float(np.max(np.abs(Ate@c-bte))); out['candidate']={'train_max_resid':rtr,'test_max_resid':rte,'nonzero_gt1e-9':int(np.sum(c>1e-9)),'c_max':float(c.max())}; out['c']=c.tolist(); print('FEASIBLE',out['candidate'],flush=True)
  # rational reconstruction denominators
  for den in [10**3,10**4,10**5,10**6]:
   cr=np.array([float(Fraction(float(x)).limit_denominator(den)) for x in c]); rte2=float(np.max(np.abs(Ate@cr-bte))); rtr2=float(np.max(np.abs(Atr@cr-btr))); print('ratden',den,rtr2,rte2,flush=True)
   out.setdefault('rational_trials',[]).append({'den':den,'train_resid':rtr2,'test_resid':rte2})
   if rte2<1e-8 and rtr2<1e-8:
    out['c_rational']=[str(Fraction(float(x)).limit_denominator(den)) for x in c]; out['rational_den']=den; break
 else:
  # Farkas min b^T y s.t. A^T y >=0, |y|<=1
  r2=linprog(btr,A_ub=-Atr.T,b_ub=np.zeros(A.shape[1]),bounds=[(-1,1)]*Mtr,method='highs'); out['farkas']={'success':bool(r2.success),'min_bTy':float(r2.fun) if r2.success else None,'min_ATy':float(np.min(Atr.T@r2.x)) if r2.success else None,'y_norm2':float(np.linalg.norm(r2.x)) if r2.success else None}; out['farkas_y']=r2.x.tolist() if r2.success else None
  # max t with Ac + t*1 = b, c>=0: variables c(586?); constraints A c + t*1=b; maximize t -> minimize -t
  ncol=A.shape[1]; Aeq2=np.hstack([Atr,np.ones((Mtr,1))]); cobj=np.r_[np.zeros(ncol),-1.0]
  r3=linprog(cobj,A_eq=Aeq2,b_eq=btr,bounds=[(0,None)]*ncol+[(None,None)],method='highs'); out['max_t']={'success':bool(r3.success),'value':float(r3.x[-1]) if r3.success else None,'status':str(r3.message)}
  print('farkas',out['farkas'],'max_t',out['max_t'],flush=True)
 out['seconds']=round(time.time()-t0,2)
 with open(os.path.join(OUT,f'01_n2_handelman_d{dmax}.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote')
if __name__=='__main__': main()
