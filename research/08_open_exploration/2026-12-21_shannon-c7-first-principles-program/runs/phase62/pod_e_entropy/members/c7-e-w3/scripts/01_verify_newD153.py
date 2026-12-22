#!/usr/bin/env python3
"""Phase 62 (c7-e-w3): independent verification newest n12 D153 record; weight hist/separating prefix/edit counts; search/order guidance theory."""
import functools,itertools,json,math
from pathlib import Path
import numpy as np
from collections import Counter
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7));theta=7/(1+2*u1);ln1u=math.log(1/u1)
@functools.lru_cache(maxsize=None)
def phi(C):
 C=float(C)
 if C>=1:return 0.0
 if C<=1/7:return math.log(7)
 best=1e9
 for m in range(2,8):
  V=C-1/m
  if V<-1e-14:continue
  V=max(0.,V)
  for k in range(1,m):
   db=math.sqrt(V*(m-k)/(k*m));da=math.sqrt(V*k/((m-k)*m));b=1/m+db;a=1/m-da
   if a<-1e-12:continue
   a=max(0.,a);ent=-k*b*math.log(b)-(m-k)*(a*math.log(a) if a>0 else 0.)
   if ent<best:best=ent
 return best
def rref(rows,n=12):
 A=[[int(v)%7 for v in r] for r in rows if any(int(v)%7 for v in r)];piv=[];r=0
 for c in range(n):
  p=next((i for i in range(r,len(A)) if A[i][c]%7),None)
  if p is None:continue
  A[r],A[p]=A[p],A[r];inv=pow(A[r][c]%7,5,7);A[r]=[(v*inv)%7 for v in A[r]]
  for i in range(len(A)):
   if i!=r and A[i][c]%7:
    f=A[i][c]%7;A[i]=[(A[i][j]-f*A[r][j])%7 for j in range(n)]
  piv.append(c);r+=1
  if r==len(A):break
 return A[:r],piv
V=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64)
V=V[np.any(V!=0,axis=1)]
def hitbad(rows):
 A=np.array(rref(rows)[0],int);co=(V@A)%7;return int(np.sum(~np.any((co==3)|(co==4),axis=1)))
RAW=np.array(list(itertools.product((-1,0,1),repeat=12)),dtype=np.int8)
def trie_stats(D,wt):
 n=12;W=u1**np.asarray(wt,float);Z=float(W.sum());p=W/Z;mu=float(np.dot(p,wt));target=mu*ln1u
 lev=[dict() for _ in range(n+1)]
 for d,pr in zip(D,p):
  for L in range(n+1):
   key=tuple(int(x) for x in d[:L]);lev[L][key]=lev[L].get(key,0.)+float(pr)
 EC=[0.]*n;EL=[0.]*n;EP=[0.]*n
 for i in range(n):
  child={}
  for ch,cm in lev[i+1].items():child.setdefault(ch[:i],[]).append(cm)
  for par,m in lev[i].items():
   if m<=0:continue
   C=sum((cm/m)**2 for cm in child.get(par,[]));EC[i]+=m*C;EL[i]+=m*(-math.log(C));EP[i]+=m*phi(C)
 cf=float(np.dot(p,p));return {'D_size':len(D),'Z':Z,'Ea':mu,'target':target,'R2':float(sum(EL)-target),'R_phi':float(sum(EP)-target),'R_J':float(sum(-math.log(x) for x in EC)-target),'R_full':float(-math.log(cf)-target),'C_full':cf,'EC':EC,'EH':[0.0]*n}
def evalK(rows):
 rr,piv=rref(rows);rank=len(rr);bad=hitbad(rows);mask=np.all((RAW.astype(np.int32)@np.array(rr,int).T)%7==0,axis=1);D=RAW[mask];wt=np.sum(D!=0,axis=1).astype(float);st=trie_stats(D,wt);st.update({'rank':rank,'pivots':piv,'hitting_bad':bad,'R_rows_rref':rr});return st,D
K=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
st,D=evalK(K.tolist());wt=np.sum(D!=0,axis=1);hist=dict(sorted((int(k),int(v)) for k,v in Counter(wt.tolist()).items()))
print('rank',st['rank'],'bad',st['hitting_bad'],'D',st['D_size'],'Z',st['Z']);print('Rphi %.15f R2 %.15f RJ %.12f Rfull %.12f target %.12f'%(st['R_phi'],st['R2'],st['R_J'],st['R_full'],st['target']));print('hist',hist);print('EC',st['EC'])
# separating prefix counts
sep={}
for kk in [4,5,6,7,8]:
 good=[]
 for SS in itertools.combinations(range(12),kk):
  if len(set(map(tuple,D[:,SS].tolist())))==len(D):
   good.append(list(SS))
 sep[kk]=dict(count=len(good),examples=good[:5])
 print('sep',kk,len(good),good[:2])
# all288 edit rank/hit classification
rankdrops=0;hitfails=0;feas=0
for i in range(4):
 for j in range(12):
  for dl in range(1,7):
   A=K.copy();A[i,j]=(A[i,j]+dl)%7
   rr,_=rref(A.tolist());bad=hitbad(A.tolist())
   if len(rr)<4:rankdrops+=1
   if bad>0:hitfails+=1
   if len(rr)==4 and bad==0:feas+=1
print('edits',rankdrops,hitfails,feas)
out=dict(K=K.tolist(),rank=st['rank'],hitting_bad=st['hitting_bad'],D_size=st['D_size'],Z=st['Z'],weight_hist=hist,
         R_phi=st['R_phi'],R2=st['R2'],R_J=st['R_J'],R_full=st['R_full'],Ea=st['Ea'],target=st['target'],C_full=st['C_full'],EC=st['EC'],
         separating_prefix=sep,edits=dict(total=288,rank_drops=rankdrops,hitting_failures=hitfails,feasible_rank4_hitting=feas),
         reported=dict(Rphi_range=[.5590882802896,.559088280289622],R2=.334066366978966,RJ=.2517945674526,Rfull=-.1444046802902,D=153),
         theory=dict(verification="Independent rank4 (RREF), hitting all2400 nonzero codewords (bad0), D=Kperp cap{0,+-1}^12=153, weight histogram, Z, exact phi(C) two-level trie evaluation; Rphi/R2/RJ/Rfull recomputed and compared to Pod S w1 reported record.",
                     search_guidance="Newest D153 record is a different row space from Phase60 D153 base (different weight histogram though same D/Z; D not a unique descriptor). Multi-start evolutionary/annealing over general rank4 hitting subspaces + coordinate order: RREF canonicalization/dedup; moves single/multi-entry edits, row replacement/crossover+re-RREF, pivot/column shears, coordinate swaps/insertions/reversals/permutations; hitting repair/penalty over2400 bad words; exact D-trie eval with high precision phi (grid artifacts ~5e-6); archive diversity by weight hist/D/Rphi; couples order optimization (Rphi order-dependent, D invariant). Only bounds Rphi>=R2>=RJ,Rphi>=-target,Rphi<=H-L; stochastic search no global optimality proof; no new best/negative/Theta claim in this theory member."))
with open(OUT/"01_verify_newD153.json","w") as f:json.dump(out,f,indent=1,default=str)
