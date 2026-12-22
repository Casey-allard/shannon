import numpy as np,json,math,itertools,time
from decimal import Decimal,getcontext
getcontext().prec=180
root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/'
def rref(A):
 A=np.array(A,dtype=np.int64)%7; m,n=A.shape; rr=0; piv=[]
 for c in range(n):
  q=next((i for i in range(rr,m) if A[i,c]),None)
  if q is None: continue
  A[[rr,q]]=A[[q,rr]]; A[rr]=A[rr]*pow(int(A[rr,c]),-1,7)%7
  for i in range(m):
   if i!=rr and A[i,c]: A[i]=(A[i]-int(A[i,c])*A[rr])%7
  piv.append(c); rr+=1
  if rr==m: break
 return A[:rr],piv
def rank(A): return 0 if len(A)==0 else rref(A)[0].shape[0]
def nullspace(C):
 C=np.array(C,dtype=np.int64)%7
 if C.size==0: return np.eye(C.shape[1],dtype=np.int64)
 R,pivs=rref(C); m=C.shape[1]; free=[j for j in range(m) if j not in set(pivs)]; out=[]
 for f in free:
  v=np.zeros(m,dtype=np.int64); v[f]=1
  for i,p in enumerate(pivs): v[p]=(-R[i,f])%7
  out.append(v)
 return np.array(out,dtype=np.int64)
# exact u and masses
u=Decimal("0.5549581320873711914221948")
for _ in range(160):
 f=u*u*u-2*u*u-u+1; fp=3*u*u-4*u-1; nx=u-f/fp
 if nx==u: break
 u=nx
uw=[u**k for k in range(64)]
delta=Decimal('0.00059533625990383919424988673576695596624062731074385044533918971000410328649933386840371531645617360238698570764919519569063570635753387390199447666938515771563691170332205138007')
mut=Decimal('0.05588606702367638')
pstar=Decimal('0.5260475418008435153238273859896598040768669968576175172599212397134607949558099360410617960977417844')
Bmax=delta*(Decimal(1)-pstar)/(delta+mut)
print('Bmax',Bmax)
# build Ds
D21=np.load(root+'phase94/pod_v_verify/c7-v-w2/outputs/cand_coset_zero_indep.npy').astype(np.int64)
K21=np.array(json.load(open(root+'phase92/pod_v_verify/c7-v-w2/outputs/baseline_n21_K21.json')),dtype=np.int64)
ext=json.load(open(root+'phase95/pod_v_verify/c7-v-w2/outputs/cand8_extract.json')); KB={int(e['B']):np.array(e['K_B'],dtype=np.int64)%7 for e in ext.values()}; K3=KB[3]
X3=np.array(list(itertools.product((-1,0,1),repeat=3)),dtype=np.int8); S3=(X3.astype(np.int64)@K3.T)%7; D3=X3[S3[:,0]==0]; Dp=np.load(root+'phase94/pod_v_verify/c7-v-w2/outputs/cand_coset_plus_indep.npy'); Dm=-Dp; blocks=[]
for y in D3:
 v=int(y[0])%7; x=D21 if v==0 else (Dp if v==1 else Dm); blocks.append(np.concatenate([np.tile(y,(len(x),1)),x],axis=1))
D24=np.concatenate(blocks,axis=0).astype(np.int64); K24=np.zeros((8,24),dtype=np.int64); tstar=np.array([0,0,3,0,0,6,0]); U=np.zeros((7,3),dtype=np.int64); U[:,0]=(-tstar)%7; K24[:7,:3]=U; K24[:7,3:]=K21; K24[7:,:3]=K3
D30=np.load(root+'phase94/pod_v_verify/c7-v-w2/outputs/cand_D30_rows_indep.npy').astype(np.int64); K30=np.load(root+'phase94/pod_v_verify/c7-v-w2/outputs/cand_K30_indep.npy').astype(np.int64)
out={'Bmax':str(Bmax),'delta':str(delta),'mu':str(mut),'pstar':str(pstar),'B':{}}
for nm,D in [('n21',D21),('n24new',D24),('n30new',D30)]:
 t0=time.time(); N,L=D.shape; wt=np.count_nonzero(D,axis=1); Z=sum((uw[int(k)] for k in wt),Decimal(0)); p_dec=[uw[int(k)]/Z for k in wt]; p=np.array([float(x) for x in p_dec]); mass={int(w):uw[int(w)]/Z for w in np.unique(wt)}
 # basis coordinates
 Brows,piv=rref(D); d=len(piv); E=(D%7)[:,piv]%7; print('==',nm,'N',N,'spanrank',d,'Z',str(Z)[:30],flush=True)
 forced=[]; S=[]; steps=[]; failed=None
 for ww in sorted(int(x) for x in np.unique(wt)):
  if S and rank(np.vstack(S))==d: break
  G=D[wt==ww]; mw=mass[ww]; k=int(Bmax/mw)  # floor exact Decimal
  nG=len(G); r0=rank(np.vstack(S)) if S else 0
  if k>=nG:
   failed=('k>=nG',ww,nG,k); break
  base=np.vstack(S+[G]) if S else G
  rbase=rank(base); badT=False; checked=0
  for ts in range(0,k+1):
   for T in itertools.combinations(range(nG),ts):
    checked+=1; keep=np.ones(nG,dtype=bool); keep[list(T)]=False; rem=np.vstack(S+[G[keep]]) if keep.any() else (np.vstack(S) if S else np.zeros((0,L),dtype=np.int64))
    if rank(rem)!=rbase: badT=True; break
   if badT: break
  if badT:
   failed=('robust_fail',ww,nG,k); break
  S=[base]; forced.append(ww); steps.append({'w':ww,'rows':nG,'mass':str(mw),'kmax':k,'subsets_checked':checked,'rank_after':int(rbase)}); print(' forced',ww,'m',str(mw)[:28],'k',k,'checked',checked,'rank',rbase,flush=True)
  if rbase==d: break
 # after forced S, residual functionals in dual W dim d vanish on S
 rS=rank(np.vstack(S)) if S else 0; residual_dim=d-rS; res={'forced_weights':forced,'forced_rank':rS,'forced_steps':steps,'failed':failed,'residual_dim':residual_dim}
 if nm!='n30new':
  # enumerate all nonzero functionals in residual subspace
  C=(np.vstack(S) if S else np.zeros((0,L),dtype=np.int64))[:,piv]%7 if S else np.zeros((0,d),dtype=np.int64)
  Zb=nullspace(C)
  best=(1e9,None); cnt=0; bestDec=None
  for coeffs in itertools.product(range(7),repeat=Zb.shape[0]):
   if all(c==0 for c in coeffs): continue
   v=np.sum(np.array(coeffs,dtype=np.int64)[:,None]*Zb,axis=0)%7; z=(E@v)%7; outside=float(np.sum(p[z!=0])); cnt+=1
   if outside<best[0]: best=(outside,coeffs); bestDec=sum((p_dec[i] for i in range(N) if z[i]!=0),Decimal(0))
  print(' residual dim',residual_dim,'enumerated',cnt,'min_outside',best[0],'dec',str(bestDec)[:45],'Bmax',str(Bmax)[:30],flush=True)
  res.update({'residual_enum_complete':True,'residual_count':cnt,'min_outside_float':best[0],'min_outside_dec':str(bestDec),'min_outside_gt_Bmax':bool(bestDec>Bmax),'max_zero_mass_float':1-best[0],'best_coeffs':list(best[1])})
 else:
  # n30 branch: after forced w0,3,4,5 (S rank9), handle weight6 support<=3 / weight6 zero
  idx6=np.where(wt==6)[0]; G6=D[idx6]; r6=rank(np.vstack(S+[G6])); m6=mass[6]
  # functionals vanishing on S and all G6 except T subset size<=3. k6=floor(Bmax/m6)=3
  drop=[]
  for ts in range(0,4):
   for T in itertools.combinations(range(len(G6)),ts):
    keep=np.ones(len(G6),dtype=bool); keep[list(T)]=False; rrem=rank(np.vstack(S+[G6[keep]]))
    if rrem<r6: drop.append(T)
  # only minimal drop subsets needed; supersets covered by minimal pair
  minimal=[T for T in drop if len(T)<=2 or not any(set(P).issubset(set(T)) for P in drop if len(P)<len(T))]
  print(' n30 r6',r6,'g6',len(G6),'drop counts by size',{k:sum(1 for T in drop if len(T)==k) for k in range(4)},'minimal',len(minimal),flush=True)
  # rows low weights <=10 for fast pruning
  idxlow=np.where(wt<=10)[0]; Elow=E[idxlow]; plow=p[idxlow]; wlow=wt[idxlow]
  candidates=[]; box={'best':[1e9,None,None],'cnt':0}
  def eval_space(Zbasis,label):
   dim=Zbasis.shape[0]; count=0
   for coeffs in itertools.product(range(7),repeat=dim):
    if all(c==0 for c in coeffs): continue
    v=np.sum(np.array(coeffs,dtype=np.int64)[:,None]*Zbasis,axis=0)%7; zlow=(Elow@v)%7; lowmass=float(np.sum(plow[zlow!=0]))
    if lowmass>float(Bmax)+1e-12: continue
    z=(E@v)%7; outside=float(np.sum(p[z!=0])); count+=1; box['cnt']+=1
    if outside<box['best'][0]: box['best']=[outside,label,coeffs]
    if outside<=float(Bmax)+1e-10: candidates.append((label,coeffs,outside))
   return count
  # case weight6 zero: residual vanish S+G6
  C0=np.vstack(S+[G6])[:,piv]%7; Z0=nullspace(C0); cnt0=eval_space(Z0,'w6_all_zero'); print(' case w6zero dim',Z0.shape[0],'evaluated survivors',cnt0,'best',box['best'][0],flush=True)
  # cases weight6 support<=3: minimal drop T (size2 likely); functionals vanish S,G6\\T
  for T in minimal:
   keep=np.ones(len(G6),dtype=bool); keep[list(T)]=False; base=np.vstack(S+[G6[keep]]); C=base[:,piv]%7; Zt=nullspace(C); cnt=eval_space(Zt,'drop_'+str(T)); print(' drop',T,'dim',Zt.shape[0],'survivors',cnt,'best',box['best'][0],flush=True)
  res.update({'n30_branch':True,'r6':int(r6),'drop_count_by_size':{str(k):int(sum(1 for T in drop if len(T)==k)) for k in range(4)},'minimal_drop_subsets':[list(T) for T in minimal],'enumerated_survivor_count':box['cnt'],'min_outside_float':box['best'][0],'min_outside_label':box['best'][1],'min_outside_coeffs':box['best'][2],'candidates_le_Bmax':candidates[:10],'min_outside_gt_Bmax':bool(box['best'][0]>float(Bmax)),'rigorous_forced_and_branch':True})
  print(' n30 best outside',box['best'][0],'label',box['best'][1],'candidates<=Bmax',candidates[:3],flush=True)
 out['B'][nm]=res
with open('outputs/phase100_hyperplane_certificate_own.json','w') as f: json.dump(out,f,indent=2)
print('DONE')
