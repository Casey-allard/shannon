"""02_assemble_d5_lp.py -- n=2 degree<=5 Handelman LP (8532 orbit columns)."""
import itertools,json,math,os,sys,time
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import null_space
from fractions import Fraction
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); sys.path.insert(0,HERE)
import q2_lib as q
P=7; N=49; C0=q.C0; U1=q.U1; TH=q.TH; M=q.M; LN=q.LINV
def group_maps():
 pts=list(itertools.product(range(P),repeat=2)); idx={x:i for i,x in enumerate(pts)}; maps=[]
 for perm in [(0,1),(1,0)]:
  for sg in [(1,1),(1,-1),(-1,1),(-1,-1)]:
   lin=[idx[(sg[0]*pts[i][perm[0]]%P, sg[1]*pts[i][perm[1]]%P)] for i in range(N)]
   for t in pts: maps.append([idx[((pts[lin[i]][0]+t[0])%P,(pts[lin[i]][1]+t[1])%P)] for i in range(N)])
 return np.array(maps,dtype=np.int16)
def orbit_lower(d,maps):
 # generate all sorted multisets degree d and orbit under all maps; return idxs (raw,d), oids
 if d==2: ms=[(i,j) for i in range(N) for j in range(i,N)]
 elif d==3: ms=[(i,j,k) for i in range(N) for j in range(i,N) for k in range(j,N)]
 elif d==4: ms=[(i,j,k,l) for i in range(N) for j in range(i,N) for k in range(j,N) for l in range(k,N)]
 unseen=set(ms); idxs=[]; oids=[]; oid=0
 while unseen:
  a=next(iter(unseen)); arr=np.array(a,dtype=np.int64)
  mapped=np.stack([maps[:,int(x)] for x in a],axis=1); mapped.sort(axis=1); codes=np.zeros(len(maps),dtype=np.int64)
  for j in range(d): codes=codes*N+mapped[:,j]
  # decode unique codes to tuples
  orb=set()
  for code in np.unique(codes).tolist():
   t=code; vals=[]
   for _ in range(d): vals.append(t%N); t//=N
   orb.add(tuple(reversed(vals)))
  idxs.extend(sorted(orb)); oids.extend([oid]*len(orb)); unseen-=orb; oid+=1
 return np.array(idxs,dtype=np.int64),np.array(oids,dtype=np.int32)
def main():
 t0=time.time(); maps=group_maps(); rng=np.random.default_rng(20261225)
 W,K,V=q.data(); B=null_space(W); u=np.ones(N)/N; print('face B',B.shape,'W u-m1',np.max(np.abs(W@u-M)),flush=True)
 # orbit data lower
 data={}
 for d in [2,3,4]:
  t=time.time(); idxs,oids=orbit_lower(d,maps); data[d]=(idxs,oids); print('lower d',d,'orbits',oids.max()+1,'raw',len(oids),'time',time.time()-t,flush=True)
 # degree5 from saved
 t=time.time(); z=np.load(os.path.join(OUT,'deg5_orbits_members.npz')); codes=z['codes'].astype(np.int64); lengths=z['lengths']; norb=len(lengths); oids5=np.repeat(np.arange(norb,dtype=np.int32),lengths)
 idxs5=np.empty((len(codes),5),dtype=np.int64)
 tmp=codes.copy()
 for j in range(4,-1,-1): idxs5[:,j]=tmp%N; tmp//=N
 data[5]=(idxs5,oids5); print('deg5 loaded',len(codes),norb,'time',time.time()-t,flush=True)
 # sample true face points
 Mtr=80; Mte=20
 def sample(M):
  Pts=[]; 
  for i in range(M):
   zz=rng.standard_normal(B.shape[1]); dz=B@zz; mn=dz.min(); target=1e-5 if i%3 else 1e-4; alpha=(target-u[0])/mn if mn<0 else 0.05/max(dz.max(),1e-12); p=u+alpha*dz
   if p.min()<0: p=np.maximum(p,0); p/=p.sum()
   Pts.append(p)
  return np.array(Pts)
 Ptr=sample(Mtr); Pte=sample(Mte); Pall=np.vstack([Ptr,Pte]); MM=len(Pall)
 t=time.time(); cols=[np.ones(MM),Pall.sum(axis=1)]
 for d in [2,3,4,5]:
  idxs,oids=data[d]; vals=np.ones((MM,len(idxs)),dtype=np.float64)
  for j in range(d): vals*=Pall[:,idxs[:,j]]
  no=int(oids.max())+1; colsd=np.empty((MM,no))
  for r in range(MM): colsd[r]=np.bincount(oids,weights=vals[r],minlength=no)
  cols.extend([colsd[:,k] for k in range(no)]); del vals
 print('A built',MM,'x',len(cols),'time',time.time()-t,flush=True)
 A=np.array(cols).T; Atr=A[:Mtr]; Ate=A[Mtr:]; btr=np.array([q.Lval(p) for p in Ptr]); bte=np.array([q.Lval(p) for p in Pte])
 sv=np.linalg.svd(Atr,compute_uv=False); rank=int(np.sum(sv>sv[0]*1e-10)); print('rank',rank,'sv',sv[0],sv[-1],flush=True)
 np.savez(os.path.join(OUT,'n2_d5_Ab.npz'),A=A,b=np.r_[btr,bte])
 t=time.time(); res=linprog(np.zeros(A.shape[1]),A_eq=Atr,b_eq=btr,bounds=[(0,None)]*A.shape[1],method='highs'); print('LP',res.status,res.message,'time',time.time()-t,flush=True)
 out={'C0star':C0,'cols':int(A.shape[1]),'orbit_counts':{'deg0':1,'deg1':1,'deg2':10,'deg3':73,'deg4':808,'deg5':7639},'M_train':Mtr,'M_test':Mte,'rank_train':rank,'sv_max':float(sv[0]),'sv_min':float(sv[-1]),'LP':{'success':bool(res.success),'status':int(res.status),'message':str(res.message)}}
 if res.success:
  c=res.x; out['candidate']={'train_resid':float(np.max(np.abs(Atr@c-btr))),'test_resid':float(np.max(np.abs(Ate@c-bte))),'nonzero':int(np.sum(c>1e-9))}; out['c']=c.tolist(); print('FEASIBLE',out['candidate'],flush=True)
 else:
  r2=linprog(btr,A_ub=-Atr.T,b_ub=np.zeros(A.shape[1]),bounds=[(-1,1)]*Mtr,method='highs'); out['farkas']={'success':bool(r2.success),'min_bTy':float(r2.fun) if r2.success else None,'min_ATy':float(np.min(Atr.T@r2.x)) if r2.success else None,'y_norm2':float(np.linalg.norm(r2.x)) if r2.success else None}; out['farkas_y']=r2.x.tolist() if r2.success else None
  if r2.success:
   y=r2.x
   for den in [100,1000,10000]:
    yr=np.round(y*den)/den; minAT=float(np.min(Atr.T@yr)); bTy=float(btr@yr); print('rat',den,bTy,minAT,flush=True)
    if bTy<0 and minAT>=-1e-9: out['farkas_rational']={'den':den,'bTy':bTy,'min_ATy':minAT,'y_num':[int(v) for v in np.round(y*den).astype(int)]}; break
  ncol=A.shape[1]; r3=linprog(np.r_[np.zeros(ncol),-1.0],A_eq=np.hstack([Atr,np.ones((Mtr,1))]),b_eq=btr,bounds=[(0,None)]*ncol+[(None,None)],method='highs'); out['max_t']={'success':bool(r3.success),'value':float(r3.x[-1]) if r3.success else None}; print('farkas',out['farkas'],'rat',out.get('farkas_rational',{}).get('den'),'max_t',out['max_t'],flush=True)
 out['seconds']=round(time.time()-t0,2)
 with open(os.path.join(OUT,'02_n2_d5_lp.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote')
if __name__=='__main__': main()
