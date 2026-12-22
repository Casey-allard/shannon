"""02_n30_certificate.py -- complete rigorous hyperplane outside-mass certificate for B=n30new via forced weights<=5 + weight6 support<=3 branch enumeration."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
U1=1/(2*math.cos(math.pi/7)); R=np.load(os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')).ravel(); R0=float(R[0]); Rmin=float(R[sum(int(x)*7**i for i,x in enumerate([0,0,3,0,0,6,0]))]); delta=R0-Rmin; Rhigh=float(np.min(R[R>R0+1e-12])); c=Rhigh-R0; pstar=0.5260475418008436; Bmax=delta*(1-pstar)/(delta+c); Ftarget=delta*pstar
D=np.load(os.path.join(root,'phase94/pod_e_entropy/members/c7-e-w1/work/Dnew.npy')).astype(np.int64)%7; wt=np.load(os.path.join(root,'phase94/pod_e_entropy/members/c7-e-w1/work/Dnew_wt.npy')).astype(int); N,L=D.shape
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
def rank(A): return len(rref(A)[0]) if len(A) else 0
def nullspace(C):
 C=np.array(C,dtype=np.int64)%7; Rr,pivs=rref(C); m=C.shape[1]; free=[j for j in range(m) if j not in set(pivs)]; basis=[]
 for f in free:
  v=np.zeros(m,dtype=np.int64); v[f]=1
  for i,p in enumerate(pivs): v[p]=(-Rr[i,f])%7
  basis.append(v)
 return np.array(basis,dtype=np.int64)
fullbasis,pivfull=rref(D); d=len(fullbasis); E=(D[:,pivfull])%7; print('N,L,d',N,L,d,flush=True)
# basis coords: since fullbasis RREF with pivot columns pivfull, any row y in V satisfies y=coords@fullbasis; coords=y[:,pivfull]. verify
# weights
Z=float(sum(U1**int(x) for x in wt)); mw={int(w):float(U1**int(w)/Z) for w in np.unique(wt)}; p=np.array([U1**int(x) for x in wt])/Z; t0=time.time()
# force weights<=5 using subsets checks as before (n30 groups k values: wt0 k0,3 k0,4 k0,5 k1)
S=np.zeros((0,L),dtype=np.int64); forced=[]; steps=[]
for ww in [0,3,4,5]:
 G=D[wt==ww]; m=mw[ww]; nG=len(G); k=int(math.floor(Bmax/m+1e-15)); rbase=rank(np.vstack([S,G])); total=0; bad=False
 for ts in range(0,min(k,nG)+1):
  for T in itertools.combinations(range(nG),ts):
   total+=1; keep=np.ones(nG,dtype=bool); keep[list(T)]=False; rem=np.vstack([S,G[keep]]) if keep.any() else S
   if rank(rem)!=rbase: bad=True; break
  if bad: break
 print('wt',ww,'m',m,'k',k,'subsets',total,'rankbase',rbase,'robust',not bad,flush=True)
 assert not bad; S=np.vstack([S,G]); forced.append(int(ww)); steps.append({'weight':ww,'rows':nG,'ind_mass':m,'k':k,'subsets_checked':total,'span_rank':rbase})
# weight6 group
w=6; G=D[wt==w]; m6=mw[w]; k6=int(math.floor(Bmax/m6+1e-15)); print('weight6 m',m6,'group',len(G),'k',k6,flush=True)
rS=rank(S); rbase=rank(np.vstack([S,G])); print('rankS',rS,'rank S+G6',rbase,flush=True)
# branch T subsets size<=k6; empty branch separately
branch_info=[]; min_outside_global=1e9; min_info=None; candidates_checked=0; survivors=0; total_funcs=0
# helper evaluate residual subspace and filter weight7 then full
base_rest=np.vstack([S,G]); w7rows=np.nonzero(wt==7)[0]; w7D=D[w7rows]; Nrest=np.nonzero(wt>=7)[0]; Drest=D[Nrest]; wrest=wt[Nrest]; prest=p[Nrest]
def eval_full(v):
 z=(E@v)%7; return float(np.sum(p[z!=0]))
# empty T
emptydata=[[], S, G, rbase]
branches=[((), np.vstack([S,G]))]
for ts in range(1,k6+1):
 for T in itertools.combinations(range(len(G)),ts):
  keep=np.ones(len(G),dtype=bool); keep[list(T)]=False; rows=np.vstack([S,G[keep]]) if keep.any() else S
  if rank(rows)<rbase: branches.append((T,rows))
print('branches size1?',sum(1 for T,_ in branches if len(T)==1),'total branches',len(branches),'sec',round(time.time()-t0,2),flush=True)
for T,rows in branches:
 ts=len(T); charge=ts*m6; budget=Bmax-charge
 if budget< -1e-15: continue
 C=rows[:,pivfull]%7; Zb=nullspace(C); dim=Zb.shape[0]
 if dim==0: continue
 # enumerate all nonzero alpha in F7^dim (dim<=4)
 A=np.array([c for c in itertools.product(range(7),repeat=dim) if any(c)],dtype=np.int64).T # dim x M
 M=A.shape[1]; total_funcs+=M
 # evaluate on weight7 rows
 Z7=(w7D[:,pivfull]%7)@Zb.T %7 # N7 x dim
 Z7A=(Z7@A)%7 # N7 x M
 counts7=np.count_nonzero(Z7A,axis=0)
 rembudget=budget
 allow=(counts7*mw[7] <= budget+1e-15)
 cand=np.nonzero(allow)[0]
 survivors+=len(cand)
 # minimum outside from weight7 alone among all
 # check full outside for candidates
 for ci in cand:
  alpha=A[:,ci]; v=(Zb.T@alpha)%7; out=eval_full(v); out_total=charge+out # out already includes weight>=7 plus maybe? v vanishes on S,G\T; on T may be nonzero; eval_full includes T too! avoid double charge: eval_full includes all rows including T; just use eval_full
  out_total=out
  if out_total<min_outside_global: min_outside_global=float(out_total); min_info={'T':[int(x) for x in T],'charge':float(charge),'alpha':[int(x) for x in alpha],'v':v.tolist(),'counts7':int(counts7[ci])}
  if out_total<=Bmax+1e-15:
   print('*** CANDIDATE <= Bmax ***',T,out_total,flush=True)
 # stats
 branch_info.append({'T_size':ts,'dim':int(dim),'functionals':int(M),'weight7_allow':int(allow.sum()),'min_full_outside_this_branch':None})
 if len(branch_info)<=12 or ts==0 or (len(branch_info)%20==0): print('branch',len(branch_info),'Tsize',ts,'dim',dim,'funcs',M,'cand7',len(cand),'minout',min_outside_global,'sec',round(time.time()-t0,1),flush=True)
print('CERT DONE branches',len(branch_info),'total functionals',total_funcs,'cand7',survivors,'min_outside',min_outside_global,'min_info',min_info,'Bmax',Bmax,'min>Bmax?',min_outside_global>Bmax,'sec',round(time.time()-t0,2),flush=True)
out={'B':'n30new','shape':[N,L],'Z':Z,'span_rank':int(d),'Bmax':Bmax,'Ftarget_positive':Ftarget,'forced_weights':forced,'steps':steps,'weight6_group':int(len(G)),'weight6_mass':m6,'weight6_k':int(k6),'branch_count':len(branch_info),'branches':branch_info,'total_functionals_evaluated':int(total_funcs),'candidates_after_weight7_budget':int(survivors),'min_outside_found':float(min_outside_global),'min_outside_info':min_info,'rigorous_min_outside_gt_Bmax':bool(min_outside_global>Bmax),'rigorous_max_zero_upper_bound':float(1-Bmax) if min_outside_global>Bmax else None,'seconds':round(time.time()-t0,2)}
json.dump(out,open(os.path.join(OUT,'02_n30_certificate.json'),'w'),indent=1); print('SAVED',flush=True)
