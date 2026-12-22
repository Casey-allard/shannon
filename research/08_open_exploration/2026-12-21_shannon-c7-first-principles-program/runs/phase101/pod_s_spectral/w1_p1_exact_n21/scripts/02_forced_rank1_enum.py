"""02_forced_rank1_enum.py -- rigorous enumeration of all functionals with bad-symbol mass<=Pbad_max (necessary to improve full rank1 gain) for B=n21."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
U=1/(2*math.cos(math.pi/7)); z=np.load(os.path.join(root,'phase96/pod_e_entropy/members/c7-e-w2/work/D_21.npz')); D=z['D'].astype(np.int64)%7; wt=z['wt'].astype(int); N,L=D.shape; w=np.array([U**int(x) for x in wt]); Z=float(w.sum()); p=w/Z
R=np.load(os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')).ravel(); R0=float(R[0]); tstar=np.array([0,0,3,0,0,6,0]);
def enc(t): return sum(int(t[i])*7**i for i in range(7))
lineR=np.array([float(R[enc(((c*tstar)%7))]) for c in range(7)]); delta=R0-lineR[1]; pstar=0.5260475418008436; Effstar=R0-delta*pstar; penalty_min=float(np.min(lineR[2:6]-R0)); Pbad_max=delta*(1-pstar)/penalty_min
print('R0',R0,'lineR',lineR,'delta',delta,'Effstar',Effstar,'penalty_min',penalty_min,'Pbad_max',Pbad_max,flush=True)
def rref(A):
 A=np.array(A,dtype=np.int64)%7; piv=[]; r=0
 for col in range(A.shape[1]):
  pi=next((i for i in range(r,len(A)) if A[i,col]),None)
  if pi is None: continue
  A[[r,pi]]=A[[pi,r]]; A[r]=A[r]*pow(int(A[r,col]),-1,7)%7
  for i in range(len(A)):
   if i!=r and A[i,col]: A[i]=(A[i]-int(A[i,col])*A[r])%7
  piv.append(col); r+=1
  if r==len(A): break
 return A[:r],piv
# build full basis of W from low weight rows: take independent rows wt<=6 first, then wt7
cand_rows=np.argsort(wt,kind='stable'); chosen=[]; chosen_idx=[]
cur=np.zeros(L,dtype=np.int64); rank_cur=0
for i in cand_rows:
 y=D[i];
 if rank_cur==13: break
 new=np.vstack([cur,y]) if rank_cur else y[None,:]; rr,_=rref(new); r=len(rr)
 if r>rank_cur: cur=rr; rank_cur=r; chosen.append(y.copy()); chosen_idx.append(int(i))
B=np.array(chosen,dtype=np.int64); print('basis rows indices',chosen_idx,'weights',[int(wt[i]) for i in chosen_idx],'ranks',len(B),flush=True)
# coordinates of all rows in basis B: since B may not RREF, solve coords by RREF(B) -> rows basis transformation; easier compute RREF basis and coords y[:,pivB]
Rb,pivB=rref(B); # Rb RREF rows are linear combos of chosen rows; coords of any row in V relative to Rb = y[:,pivB]
# But ℓ values on Rb vs chosen? We enumerate values on chosen basis B; relation coords_B: y = c @ B. Convert c from coords_Rb @ Rb expressed in B? Instead use RREF Rb as basis; rows in Rb are linear combinations of chosen low rows, not necessarily low rows allowed values. Better compute coords relative to chosen B via solving each row y = c B.
# Use RREF of B augmented: B is 13xL full row rank; coordinates c = y @ B^+? We can precompute via pivot columns of B RREF: let Rr,piv=rref(B); rows of B -> Rr; any y = (y[:,piv]) @ Rr. Rr = T @ B for some T; so c = y[:,piv] @ T. compute T solving T@B=Rr.
# Solve T: for each row of Rr express in B. Since B 13xL; use rref on B augmented identity.
M=np.hstack([B%7,np.eye(len(B),dtype=np.int64)]); Mr,_=rref(M); T=Mr[:,L:]%7; assert np.allclose((T@B)%7,Rb%7)
coords=(D[:,pivB]%7)@T%7 # N x13 coordinates in chosen basis B
# verify
assert np.all((coords@B-D)%7==0)
m6=np.unique(wt[wt<=6]) # groups
# Enumerate v11 allowed values {0,1,6} on first 11 basis rows; check rows wt<=6 all allowed
mask6=wt<=6; C6=coords[mask6,:11]; # rows in S6 should have last2 coords0? maybe rows wt<=6 span first11 basis chosen first; yes chosen first11 from wt<=6 (basis order)
print('S6 lastcoords nonzero?',np.count_nonzero(coords[mask6,11:]),'number rows',int(mask6.sum()),flush=True)
vals=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int16); print('v11 candidates',len(vals),flush=True)
t0=time.time(); survivors=[]; chunk=20000
for st in range(0,len(vals),chunk):
 V=vals[st:st+chunk].astype(np.int64); Z6=(C6@V.T)%7 # N6 x chunk
 ok=np.all((Z6==0)|(Z6==1)|(Z6==6),axis=0)
 for k in np.nonzero(ok)[0]: survivors.append(vals[st+k].astype(np.int64))
print('survivors v11',len(survivors),'sec',round(time.time()-t0,2),flush=True)
# extend v12,v13 over F7^2 with weight7 pruning; evaluate full rows for surviving extensions
bestP1=(0,None); bestCost=(1e9,None); bestP1_any=(0,None); qualified=0; total_ext=0; passed7=0
mask7=(wt==7); C7=coords[mask7]; p7=p[mask7]; C7base=C7[:,:11]; c7a=C7[:,11]; c7b=C7[:,12]
for idx,v11 in enumerate(survivors):
 base7=(C7base@v11)%7
 v12s=[]; v13s=[]
 for a12 in range(7):
  z7a=(base7+c7a*a12)%7
  for a13 in range(7):
   z7=(z7a+c7b*a13)%7; bad7=float(p7[(z7>=2)&(z7<=5)].sum())
   if bad7<=Pbad_max+1e-15: v12s.append(a12); v13s.append(a13)
 if not v12s: continue
 # evaluate all passing extensions (loop)
 for a12,a13 in zip(v12s,v13s):
  v=np.concatenate([v11,[a12,a13]]); zfull=(coords@v)%7; total_ext+=1; passed7+=1
  bad=float(np.sum(p[(zfull>=2)&(zfull<=5)])); P1=float(np.sum(p[(zfull==1)|(zfull==6)]))
  if P1>bestP1_any[0]: bestP1_any=(P1,v.tolist(),bad)
  if bad<=Pbad_max+1e-15:
   qualified+=1; cost=float(np.dot(np.bincount(zfull,weights=p,minlength=7),lineR))
   if P1>bestP1[0]: bestP1=(P1,v.tolist(),bad,cost)
   if cost<bestCost[0]: bestCost=(cost,v.tolist(),bad,P1)
print('total extensions tested after weight7 prune',total_ext,'passed7',passed7,'qualified bad<=Pbad_max',qualified,'best P1 among qualified',bestP1,'bestCost',bestCost,'bestP1_any',bestP1_any,'sec',round(time.time()-t0,2),flush=True)
# verify coordinate e10 in enumeration
e=np.zeros(13,dtype=np.int64); # value on basis rows = D[idx,10]? ℓ=e10 => v_i=B[i,10]
vcoord=(B[:,10])%7; zc=(coords@vcoord)%7; assert np.array_equal((D[:,10])%7,zc)
out={'N':N,'L':L,'Z':Z,'lineR':lineR.tolist(),'R0':R0,'delta':delta,'pstar':pstar,'Effstar':Effstar,'penalty_min':penalty_min,'Pbad_max':Pbad_max,'basis_row_indices':chosen_idx,'basis_row_weights':[int(wt[i]) for i in chosen_idx],'v11_allowed_assignments':int(len(vals)),'v11_survivors':int(len(survivors)),'total_extensions_tested_after_w7_prune':int(total_ext),'qualified_pbad_count':int(qualified),'best_P1_among_qualified':list(bestP1),'best_cost_among_qualified':list(bestCost),'best_P1_any_found':list(bestP1_any),'coordinate_e10_check':{'vcoord':vcoord.tolist(),'P1':float(np.sum(p[(zc==1)|(zc==6)])),'cost':float(np.dot(np.bincount(zc,weights=p,minlength=7),lineR))},'rigorous_no_rank1_full_gain_improvement':bool(bestCost[0]>Effstar+1e-15),'seconds':round(time.time()-t0,2)}
json.dump(out,open(os.path.join(OUT,'02_forced_rank1_enum.json'),'w'),indent=1); print('rigorous no rank1 improvement?',out['rigorous_no_rank1_full_gain_improvement'],'bestCost-Effstar',bestCost[0]-Effstar,flush=True)
