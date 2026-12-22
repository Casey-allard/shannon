"""01_exact_hyperplane.py -- rigorous forced-zero hyperplane certificate + exact enumeration of residual dual subspace for B=n24new,n21,n30new."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
U1=1/(2*math.cos(math.pi/7)); R=np.load(os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')).ravel(); R0=float(R[0]); tcode=sum(int(x)*7**i for i,x in enumerate([0,0,3,0,0,6,0])); Rmin=float(R[tcode]); delta=R0-Rmin; Rhigh=float(np.min(R[R>R0+1e-12])); c=Rhigh-R0; pstar=0.5260475418008436; Bmax=delta*(1-pstar)/(delta+c); Ftarget=delta*pstar
def rref(A):
 A=np.array(A,dtype=np.int64)%7; piv=[]; r=0
 for col in range(A.shape[1]):
  piv_i=next((i for i in range(r,len(A)) if A[i,col]),None)
  if piv_i is None: continue
  A[[r,piv_i]]=A[[piv_i,r]]; A[r]=A[r]*pow(int(A[r,col]),-1,7)%7
  for i in range(len(A)):
   if i!=r and A[i,col]: A[i]=(A[i]-int(A[i,col])*A[r])%7
  piv.append(col); r+=1
  if r==len(A): break
 return A[:r],piv
def rank_rows(A):
 if len(A)==0: return 0
 return len(rref(np.asarray(A,dtype=np.int64)%7)[0])
def nullspace(C):
 C=np.array(C,dtype=np.int64)%7; Rr,pivs=rref(C); m=C.shape[1]; free=[j for j in range(m) if j not in set(pivs)]; basis=[]
 for f in free:
  v=np.zeros(m,dtype=np.int64); v[f]=1
  for i,p in enumerate(pivs): v[p]=(-Rr[i,f])%7
  basis.append(v)
 return np.array(basis,dtype=np.int64)
def coords(D,basis,pivs): return (D.astype(np.int64)%7)[:,pivs]
out={'Bmax':Bmax,'Ftarget_positive':Ftarget,'R0':R0,'Rmin':Rmin,'delta':delta,'Rhigh':Rhigh,'c':c,'pstar':pstar,'B':{}}
configs=[('n24new','phase96/pod_e_entropy/members/c7-e-w2/work/D_24new.npz'),('n21','phase96/pod_e_entropy/members/c7-e-w2/work/D_21.npz'),('n30new','phase94/pod_e_entropy/members/c7-e-w1/work/Dnew.npy')]
for nm,path in configs:
 t0=time.time(); full=np.load(os.path.join(root,path)); D=full['D'].astype(np.int64) if hasattr(full,'files') else full.astype(np.int64); wt=(full['wt'] if hasattr(full,'files') else np.load(os.path.join(root,'phase94/pod_e_entropy/members/c7-e-w1/work/Dnew_wt.npy'))).astype(int)
 Dmod=D%7; N,L=D.shape; mw_by={int(w):float(U1**int(w)/(softZ:=np.sum([U1**int(x) for x in wt]))) for w in np.unique(wt)}; Z=float(np.sum([U1**int(x) for x in wt])); p=np.array([U1**int(x) for x in wt])/Z
 fullbasis,pivfull=rref(Dmod); d=len(fullbasis); E=coords(Dmod,fullbasis,pivfull) # N x d coords in full basis
 print('\nB',nm,D.shape,'rankV',d,'Z',Z,'sec',round(time.time()-t0,2),flush=True)
 # forcing groups
 S=[]; steps=[]; failed=None; forced_weights=[]
 for ww in sorted(np.unique(wt).tolist()):
  if rank_rows(np.vstack(S))==d if S else False: break
  G=Dmod[wt==ww]; mw=float(U1**int(ww)/Z); nG=len(G); k=int(math.floor(Bmax/mw+1e-15))
  if k>=nG: failed=('k>=nG',ww,nG,k); break
  Sarr=np.vstack(S) if S else np.zeros((0,L),dtype=np.int64); base=np.vstack([Sarr,G]); rbase=rank_rows(base); totalT=0; badT=0
  for ts in range(0,min(k,nG)+1):
   for T in itertools.combinations(range(nG),ts):
    totalT+=1; keep=np.ones(nG,dtype=bool); keep[list(T)]=False; rem=np.vstack([Sarr,G[keep]]) if keep.any() else Sarr
    if rank_rows(rem)!=rbase: badT+=1; break
   if badT: break
  if badT: failed=('robust_fail',ww,nG,k); break
  S=[base]; forced_weights.append(int(ww)); steps.append({'weight':int(ww),'rows':int(nG),'ind_mass':mw,'group_mass':float(nG*mw),'k_max':int(k),'subsets_checked':int(totalT),'span_rank_after':int(rbase)}); print(' forced',ww,'n',nG,'m',round(mw,8),'k',k,'subsets',totalT,'rank',rbase,flush=True)
  if rbase==d: break
 Sarr=S[0] if S else np.zeros((0,L),dtype=np.int64); rS=len(rref(Sarr)[0]) if len(Sarr) else 0
 # residual subspace constraints: v in F7^d orthogonal to coords of S rows
 C=coords(Sarr,fullbasis,pivfull) if len(Sarr) else np.zeros((0,d),dtype=np.int64); Zb=nullspace(C); dim=Zb.shape[0]
 print('forced weights',forced_weights,'rankS',rS,'residual dim',dim,'failed',failed,'sec',round(time.time()-t0,2),flush=True)
 # enumerate all nonzero v in residual dual subspace: values on basis V = Zb^T alpha? nullspace basis rows are vectors in F7^d -> v = sum alpha_i Zb[i].
 if dim<=4:
  n_enum=7**dim-1; best=(1e9,None,None); best_zero=(-1,None,None); vals=[]; t1=time.time(); count=0
  for coeffs in itertools.product(range(7),repeat=dim):
   if all(c==0 for c in coeffs): continue
   v=np.sum(np.array(coeffs)[:,None]*Zb,axis=0)%7; z=(E@v)%7; outside=float(np.sum(p[z!=0])); count+=1
   if outside<best[0]-1e-15: best=(outside,v.tolist(),coeffs)
   if 1-outside>best_zero[0]+1e-15: best_zero=(1-outside,v.tolist(),coeffs)
  print(' residual enum',n_enum,'count',count,'min_outside',best[0],'max_minus_outside',1-best[0],'best_v',best[1][:8],'sec',round(time.time()-t1,2),flush=True)
 else:
  # sample random residual functionals / coordinate basis; no exact
  rng=np.random.default_rng(20261200); best=(1e9,None,None); vals=[]; t1=time.time()
  for _ in range(2000):
   coeffs=rng.integers(0,7,size=dim); v=np.sum(coeffs[:,None]*Zb,axis=0)%7; z=(E@v)%7; outside=float(np.sum(p[z!=0])); vals.append(outside)
   if outside<best[0]-1e-15: best=(outside,v.tolist(),coeffs.tolist())
  print(' residual dim>4 random min_outside',best[0],'sec',round(time.time()-t1,2),flush=True)
 # rigorous conclusion if forced weights include all forced and residual enumeration
 rigorous=(dim<=4 and best[0]>Bmax) or (failed and False)
 # global lower bound: outside residual-subspace >=best; outside residual-subspace gives outside>Bmax IF induction valid for forced weights (all steps robust)
 any_outside_gt=all(s['subsets_checked']>0 for s in steps)
 out['B'][nm]={'shape':[N,L],'Z':Z,'span_rank':int(d),'weight_hist':{str(w):int((wt==w).sum()) for w in np.unique(wt).tolist()},'forced_weights':forced_weights,'forced_span_rank':int(rS),'steps':steps,'failed':failed,'residual_subspace_dim':int(dim),'residual_enum_complete':bool(dim<=4),'residual_count':int(7**dim-1) if dim<=4 else 2000,'residual_min_outside_mass':float(best[0]),'residual_max_zero_mass':float(1-best[0]),'residual_best_v':best[1],'residual_best_alpha':best[2],'rigorous_min_outside_gt_Bmax':bool(any_outside_gt and dim<=4 and best[0]>Bmax),'rigorous_max_zero_upper_bound':float(1-Bmax) if (any_outside_gt and dim<=4 and best[0]>Bmax) else None,'seconds':round(time.time()-t0,2)}
 print('RESULT',nm,'rigorous min_outside>Bmax?',out['B'][nm]['rigorous_min_outside_gt_Bmax'],'resid min outside',best[0],'max zero',1-best[0],flush=True)
json.dump(out,open(os.path.join(OUT,'01_exact_hyperplane.json'),'w'),indent=1); print('DONE',flush=True)
