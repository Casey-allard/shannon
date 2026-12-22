#!/usr/bin/env python3
"""Phase100/w4: independent exact hyperplane certificate for B=n30new via weights<=5 forced + weight6 rank-drop branch enumeration."""
import itertools,json,math,time,pathlib,numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent;root=ROOT.parents[2];OUT=ROOT/'outputs'/'02_n30_certificate.json';t0=time.time()
U1=1/(2*math.cos(math.pi/7));Bmax=0.004995645777792601;Ftarget=0.0003131751760683652
D=np.load(root/'phase94/pod_e_entropy/members/c7-e-w1/work/Dnew.npy').astype(np.int64)%7;wt=np.load(root/'phase94/pod_e_entropy/members/c7-e-w1/work/Dnew_wt.npy').astype(int);N,L=D.shape
Z=float(sum(U1**int(x) for x in wt));p=np.array([U1**int(x) for x in wt])/Z;mw={int(w):float(U1**int(w)/Z) for w in np.unique(wt)}
def rref(A):
 A=np.array(A,dtype=np.int64)%7;piv=[];r=0
 for col in range(A.shape[1]):
  pi=next((i for i in range(r,len(A)) if A[i,col]),None)
  if pi is None:continue
  A[[r,pi]]=A[[pi,r]];A[r]=A[r]*pow(int(A[r,col]),-1,7)%7
  for i in range(len(A)):
   if i!=r and A[i,col]:A[i]=(A[i]-int(A[i,col])*A[r])%7
  piv.append(col);r+=1
  if r==len(A):break
 return A[:r],piv
def nullspace(C):
 C=np.array(C,dtype=np.int64)%7;Rr,pivs=rref(C);m=C.shape[1];free=[j for j in range(m) if j not in set(pivs)];basis=[]
 for f in free:
  v=np.zeros(m,dtype=np.int64);v[f]=1
  for i,pc in enumerate(pivs):v[pc]=(-Rr[i,f])%7
  basis.append(v)
 return np.array(basis,dtype=np.int64)
# full span basis & pivot coords
fullbasis,pivfull=rref(D);dim=len(fullbasis);E=(D[:,pivfull])%7;print('N,L,dim',N,L,dim,'time',round(time.time()-t0,2),flush=True)
S=D[wt<=5];G=D[wt==6];rS=len(rref(S)[0]);rbase=len(rref(np.vstack([S,G]))[0]);print('forced<=5 rank',rS,'SG rank',rbase,'weight6',len(G),'m6',mw[6],'time',round(time.time()-t0,2),flush=True)
# validate forced weights<=5 subsets robustness (weights0,3,4,5)
forced_steps=[]
Scur=np.zeros((0,L),dtype=np.int64);forced=True
for ww in [0,3,4,5]:
 Gg=D[wt==ww];m=mw[ww];nG=len(Gg);k=int(math.floor(Bmax/m+1e-15));rbasew=len(rref(np.vstack([Scur,Gg]))[0]);cnt=0;bad=False
 for ts in range(0,min(k,nG)+1):
  for T in itertools.combinations(range(nG),ts):
   cnt+=1;keep=np.ones(nG,dtype=bool);keep[list(T)]=False;rem=np.vstack([Scur,Gg[keep]]) if keep.any() else Scur
   if len(rref(rem)[0])!=rbasew:bad=True;break
  if bad:break
 forced_steps.append({'weight':ww,'rows':nG,'ind_mass':m,'k_miss':k,'subsets_checked':cnt,'rank_after':rbasew,'robust':not bad})
 if bad:forced=False;break
 Scur=np.vstack([Scur,Gg])
print('forced robust?',forced,forced_steps,flush=True)
# quotient of G over S
RS,pivS=rref(S)
def reduce_mod(row,basis,piv):
 v=np.array(row,dtype=np.int64)%7
 for i,pc in enumerate(piv):
  c=int(v[pc])%7
  if c:v=(v-c*basis[i])%7
 return v
Gq=np.array([reduce_mod(g,RS,pivS) for g in G])
def rank_mod(A):
 if len(A)==0:return 0
 A=np.array(A,dtype=np.int64)%7;m,n=A.shape;r=0
 for c in range(n):
  pi=next((i for i in range(r,m) if A[i,c]),None)
  if pi is None:continue
  A[[r,pi]]=A[[pi,r]];A[r]=A[r]*pow(int(A[r,c]),-1,7)%7
  for i in range(r+1,m):
   if A[i,c]:A[i]=(A[i]-int(A[i,c])*A[r])%7
  r+=1
  if r==m:break
 return r
# branches: T subsets size<=3 with rank(S+G\T)<rbase; others covered by S+G forced base
branches=[((),np.vstack([S,G]))]
for ts in range(1,4):
 for T in itertools.combinations(range(len(G)),ts):
  keep=np.ones(len(G),dtype=bool);keep[list(T)]=False;rows=np.vstack([S,G[keep]]) if keep.any() else S
  if len(rref(rows)[0])<rbase:branches.append((T,rows))
print('branches',len(branches),'time',round(time.time()-t0,2),flush=True)
w7=np.nonzero(wt==7)[0];w7coords=E[w7];m7=mw[7]
def eval_full(v):
 z=(E@(v%7))%7;return float(np.sum(p[z!=0]))
best=None;total_funcs=0;survivors=0
for bi,(T,rows) in enumerate(branches):
 charge=len(T)*mw[6];budget=Bmax-charge
 if budget<-1e-15:continue
 C=rows[:,pivfull]%7;Zb=nullspace(C);dimq=Zb.shape[0]
 if dimq==0:continue
 # all nonzero projective? w1 enumerates all nonzero 7^dimq-1; use projective first nonzero=1 to cut factor6, functionals scale same
 vecs=[]
 for vec in itertools.product(range(7),repeat=dimq):
  if all(x==0 for x in vec):continue
  # projective canonical first nonzero=1
  fn=next(x for x in vec if x)
  if fn!=1:continue
  vecs.append(vec)
 A=np.array(vecs,dtype=np.int64).T # dimq x M
 M=A.shape[1];total_funcs+=M
 Z7=(w7coords@Zb.T)%7;vals7=(Z7@A)%7;counts7=np.count_nonzero(vals7,axis=0)
 allow=np.nonzero(counts7*m7<=budget+1e-15)[0];survivors+=len(allow)
 for ci in allow:
  v=(Zb.T@A[:,ci])%7;out=eval_full(v)
  if best is None or out<best[0]:best=(out,T,[int(x) for x in A[:,ci]]);print('new min outside',out,'T',T,'charge',charge,'time',round(time.time()-t0,2),flush=True)
  if out<=Bmax+1e-15:
   print('*** CANDIDATE OUTSIDE <= Bmax ***',T,out);break
 if bi%20==0 or bi==len(branches)-1:print('branch',bi,'Tsize',len(T),'dimq',dimq,'M',M,'allow',len(allow),'best',best[0] if best else None,'time',round(time.time()-t0,2),flush=True)
print('DONE total proj funcs',total_funcs,'allow7',survivors,'min outside',best[0] if best else None,'Bmax',Bmax,'rigorous>Bmax',bool(best and best[0]>Bmax),'time',round(time.time()-t0,2),flush=True)
out={'B':'n30new','shape':[N,L],'Z':Z,'span_rank':dim,'Bmax':Bmax,'Ftarget':Ftarget,'forced_steps':forced_steps,'forced_weights':[0,3,4,5],'weight6_rows':len(G),'weight6_mass':mw[6],'branches':len(branches),'total_projective_functionals_evaluated':int(total_funcs),'survivors_after_weight7_budget':int(survivors),'min_outside_found':float(best[0]) if best else None,'min_outside_info':{'T':[int(x) for x in best[1]],'alpha':best[2]} if best else None,'rigorous_min_outside_gt_Bmax':bool(best and best[0]>Bmax),'rigorous_max_zero_mass_upper':float(1-Bmax) if best and best[0]>Bmax else None,'seconds':time.time()-t0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('wrote',OUT)
