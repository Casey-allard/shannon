#!/usr/bin/env python3
# Phase97 c7-v-w2: independent exact Decimal180 recursive closure DP.
import sys,json,itertools,time
from decimal import Decimal,getcontext
import numpy as np
getcontext().prec=180
R='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/'
N=int(sys.argv[1]); OUT=sys.argv[2]
# build D atoms
ext=json.load(open(R+'phase95/pod_v_verify/c7-v-w2/outputs/cand8_extract.json')); KB={int(e['B']):np.array(e['K_B'],dtype=np.int64)%7 for e in ext.values()}
def enum(K):
 n=K.shape[1]; X=np.array(list(itertools.product((-1,0,1),repeat=n)),dtype=np.int8); return X[np.all((X.astype(np.int64)@K.T)%7==0,axis=1)]
def mitm(K):
 K=np.asarray(K,dtype=np.int64)%7; rr,n=K.shape; nL=n//2; nR=n-nL; XL=np.array(list(itertools.product((-1,0,1),repeat=nL)),dtype=np.int8); XR=np.array(list(itertools.product((-1,0,1),repeat=nR)),dtype=np.int8); SL=(XL.astype(np.int64)@K[:,:nL].T)%7; SR=(XR.astype(np.int64)@K[:,nL:].T)%7; pows=7**np.arange(rr,dtype=np.int64); codeR=SR@pows; need=(((-SL)%7)@pows); order=np.argsort(codeR); cRs=codeR[order]; XRs=XR[order]; uq,starts,cnts=np.unique(cRs,return_index=True,return_counts=True); pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); li=np.nonzero(valid)[0]; cr=cnts[pv[li]]; total=int(cr.sum()); repL=np.repeat(li,cr); off=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); st=np.repeat(starts[pv[li]],cr); return np.concatenate([XL[repL],XRs[st+off]],axis=1).astype(np.int8)
K12=np.array(json.load(open(R+'phase95/pod_s_spectral/w2_n12_coset_spectrum/outputs/01_n12_coset_spectrum.json'))['K12_rows'],dtype=np.int64)
D21=np.load(R+'phase94/pod_v_verify/c7-v-w2/outputs/cand_coset_zero_indep.npy'); D21p=np.load(R+'phase94/pod_v_verify/c7-v-w2/outputs/cand_coset_plus_indep.npy')
D3=enum(KB[3]); D15=mitm(KB[15]); D18=mitm(KB[18]); D9=enum(KB[27][6:,18:])
X12=np.array(list(itertools.product((-1,0,1),repeat=12)),dtype=np.int8); S12=(X12.astype(np.int64)@K12.T)%7; codes12=S12@(7**np.arange(4,dtype=np.int64)); D12={0:X12[codes12==0],686:X12[codes12==686]}
fa=json.load(open(R+'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json')); K6=np.array(fa['n6_K6min_D11']['K_rows'],dtype=np.int64); D6=enum(K6)
D={3:D3,6:D6,9:D9,12:D12[0],15:D15,18:D18,21:D21}
u=Decimal("0.5549581320873711914221948")
for _ in range(150):
 f=u*u*u-2*u*u-u+1; fp=3*u*u-4*u-1; nx=u-f/fp
 if nx==u: break
 u=nx
w=[u**k for k in range(61)]; ln7=Decimal(7).ln(); ln1u=-u.ln(); pc={}
def phi_dec(C):
 if C in pc: return pc[C]
 if C>=1: rr=Decimal(0)
 elif C<=Decimal(1)/7: rr=ln7
 else:
  best=None; tol=Decimal(10)**(-164)
  for mm in range(1,8):
   if abs(C-Decimal(1)/mm)<tol:
    H=Decimal(mm).ln() if mm>1 else Decimal(0)
    if best is None or H<best: best=H
  for mm in range(2,8):
   for kk in range(1,mm):
    ll=mm-kk; val=mm*C-1
    if val<0: continue
    dd=(val/Decimal(kk*ll)).sqrt(); a=(Decimal(1)-Decimal(kk)*dd)/Decimal(mm); b=a+dd
    if a<0 or b<=0: continue
    H=Decimal(0)
    if b>0: H-=Decimal(kk)*b*b.ln()
    if a>0: H-=Decimal(ll)*a*a.ln()
    if best is None or H<best: best=H
  rr=best
 pc[C]=rr; return rr
def trieR(Dx):
 Dx=np.asarray(Dx,dtype=np.int64); wt=np.count_nonzero(Dx,axis=1).astype(np.int64); m,n=Dx.shape; dig=(Dx+1).astype(np.int64); Z=sum((w[int(k)] for k in wt),Decimal(0)); Ea=sum((Decimal(int(k))*w[int(k)] for k in wt),Decimal(0))/Z; target=Ea*ln1u; p=[w[int(k)]/Z for k in wt]; parent=np.zeros(m,dtype=np.int64); mass=[Decimal(1)]; EP=Decimal(0)
 for lev in range(n):
  key=parent*3+dig[:,lev]; uk,inv=np.unique(key,return_inverse=True); ng=len(uk); mc=[Decimal(0)]*ng
  for i in range(m): mc[int(inv[i])]+=p[i]
  par=(uk//3).astype(np.int64); C=[Decimal(0)]*len(mass)
  for g in range(ng):
   q=mc[g]/mass[int(par[g])]; C[int(par[g])]+=q*q
  for b in range(len(mass)):
   cb=min(max(C[b],Decimal(1)/7),Decimal(1)); EP+=mass[b]*phi_dec(cb)
  parent=inv.astype(np.int64); mass=mc
 return EP-target
def qvec(arr):
 wt=np.count_nonzero(arr,axis=1); Z=sum((w[int(k)] for k in wt),Decimal(0)); return [sum((w[int(k)] for k in wt[arr[:,j]!=0]),Decimal(0))/Z for j in range(arr.shape[1])]
atomR={}; atomPmax={}
for n in [3,6,9,12,15,18,21]:
 t0=time.time(); Rr=trieR(D[n]); wt=np.count_nonzero(D[n],axis=1); Z=sum((w[int(k)] for k in wt),Decimal(0)); pnzs=[]
 for j in range(D[n].shape[1]):
  mask=D[n][:,j]!=0; pnzs.append(sum((w[int(k)] for k in wt[mask]),Decimal(0))/Z)
 pm=max(pnzs); atomR[n]=Rr; atomPmax[n]=pm
q21_0=qvec(D21); q21_t=qvec(D21p); q12_0=qvec(D12[0]); q12_t=qvec(D12[686]); q={'n21':(q21_0,q21_t),'n12':(q12_0,q12_t)}
RA0={'n21':atomR[21],'n12':atomR[12]}; RAt={'n21':trieR(D21p),'n12':trieR(D12[686])}; delta={'n21':RA0['n21']-RAt['n21'],'n12':RA0['n12']-RAt['n12']}
def H(A,p):
 q0,qt=q[A]; best=Decimal(-1); arg=-1
 for k in range(len(q0)):
  v=(Decimal(1)-p)*q0[k]+p*qt[k]
  if v>best: best=v; arg=k
 return (best if best>p else p),arg
nodes=[None] # node tuples
def addnode(op): nodes.append(op); return len(nodes)-1
# initial atoms
dp={}
for n in atomR:
 nid=addnode(('atom',n)); dp[n]={atomPmax[n]:{'R':atomR[n],'pmax':atomPmax[n],'rank':{3:1,6:2,9:3,12:4,15:5,18:6,21:7}[n],'id':nid}}
t0=time.time(); maxfs=0
for n in range(3,N+1,3):
 cand={}
 for s in dp.get(n,{}).values(): cand[s['pmax']]=dict(s)
 for a in range(3,n//2+1,3):
  b=n-a
  if a not in dp or b not in dp: continue
  for sa in dp[a].values():
   for sb in dp[b].values():
    Rr=sa['R']+sb['R']; pm=sa['pmax'] if sa['pmax']>=sb['pmax'] else sb['pmax']
    cur=cand.get(pm)
    if cur is None or Rr<cur['R']: cand[pm]={'R':Rr,'pmax':pm,'rank':sa['rank']+sb['rank'],'op':('add',sa['id'],sb['id'])}
 for Aname,nA in [('n21',21),('n12',12)]:
  m=n-nA
  if m<3 or m not in dp: continue
  for sm in dp[m].values():
   pnew,argk=H(Aname,sm['pmax']); Rr=sm['R']+RA0[Aname]-delta[Aname]*sm['pmax']
   cur=cand.get(pnew)
   if cur is None or Rr<cur['R']: cand[pnew]={'R':Rr,'pmax':pnew,'rank':sm['rank']+({21:7,12:4}[nA]),'op':('f2',Aname,sm['id'],argk)}
 states=sorted(cand.values(),key=lambda s:(s['R'],-s['pmax'])); bestpm=Decimal(-1); pruned=[]
 EPS=Decimal('1e-24')
 for s in states:
  if s['pmax']>bestpm+EPS:
   # materialize node for kept state
   
   if 'op' in s: s['id']=addnode(s.pop('op'))
   pruned.append(s); bestpm=s['pmax']
 dp[n]={s['pmax']:s for s in pruned}; maxfs=max(maxfs,len(pruned))
 if n%300==0: print('n',n,'frontier',len(pruned),'nodes',len(nodes),'sec',round(time.time()-t0,2),flush=True)
# output best per n and improved vs Phase96 closure84 for n<=300; nodes compressed
out={'N':N,'max_frontier':maxfs,'nodes':len(nodes),'elapsed':time.time()-t0,'atoms':{str(k):str(v) for k,v in atomPmax.items()},'states_best':{},'frontier_sizes':{}}
for n in range(3,N+1,3):
 st=min(dp[n].values(),key=lambda s:s['R']); out['states_best'][str(n)]={'R':str(st['R']),'rank':st['rank'],'pmax':str(st['pmax']),'node_id':st['id']}; out['frontier_sizes'][str(n)]=len(dp[n])
# serialize nodes referenced by best plus reachable; nodes already all kept; convert ops ids to ints JSON
out['nodes']=nodes
with open(OUT,'w') as f: json.dump(out,f)
