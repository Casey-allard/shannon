#!/usr/bin/env python3
r"""Phase96 multi-column U F2 coset mixing K=[[U,K21],[Kpartner,0]] for n36,n39,n42."""
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1
# load Phase94 w1 full exact n21 coset spectrum
specpath=root/'phase94/pod_e_entropy/members/c7-e-w1/work/R21_spec.npy'; R21=np.load(specpath).astype(np.float64).ravel(); print('R21 spec',len(R21),'min',R21.min(),'zero',R21[0],flush=True)
K21=np.array(json.load(open(root/'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json'))['n21_current_D7721']['K_rows'],dtype=np.int64)
# MITM factor D builders
def negtab(k):
 n=7**k; out=np.zeros(n,dtype=np.int64); tt=np.arange(n,dtype=np.int64); pl=1
 for _ in range(k): dg=tt%7; out+=((7-dg)%7)*pl; tt//=7; pl*=7
 return out
def mitm(K,nl,nr,neg):
 A=np.array(list(itertools.product([0,1,6],repeat=nl)),dtype=np.int8); B=np.array(list(itertools.product([0,1,6],repeat=nr)),dtype=np.int8); Ai=A.astype(np.int16); Bi=B.astype(np.int16); K=np.asarray(K,dtype=np.int64)%7
 SL=np.zeros(len(A),dtype=np.int64); SR=np.zeros(len(B),dtype=np.int64)
 for r in K: SL=SL*7+((Ai@r[:nl].astype(np.int16))%7); SR=SR*7+((Bi@r[nl:].astype(np.int16))%7)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=neg[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,nl+nr),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([A[o[li]].astype(np.int64),B[ri].astype(np.int64)],axis=1)
dt=json.load(open(root/'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json'))
K15=np.array(dt['n15final_D563']['K_rows'],dtype=np.int64); K18=np.array(dt['n18new_D2069']['K_rows'],dtype=np.int64)
t0=time.time(); D21=mitm(K21,10,11,negtab(7)); D18=mitm(K18,9,9,negtab(6)); D15=mitm(K15,7,8,negtab(5))
print('D shapes',len(D15),len(D18),len(D21),'sec',round(time.time()-t0,1),flush=True)
def encode(S): # S shape7xm -> code length m
 return (S[0]+7*S[1]+49*S[2]+343*S[3]+2401*S[4]+16807*S[5]+117649*S[6]).astype(np.int64)
def weightp(D):
 w=U1**np.sum(D!=0,axis=1); return w/w.sum()
partners={
 'n36':{'D':D15,'p':weightp(D15),'Rbase':0.687484956042697,'current':1.6343827662191052,'rankp':5,'Kp':K15},
 'n39':{'D':D18,'p':weightp(D18),'Rbase':0.8201487036631887,'current':1.7670465138281481,'rankp':6,'Kp':K18},
 'n42':{'D':D21,'p':weightp(D21),'Rbase':0.9468978101682346,'current':1.8937956203362383,'rankp':7,'Kp':K21}}
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64)
def evalU(U,D,p,Rbase):
 U=np.asarray(U,dtype=np.int64)%7; S=(-(U@D.T))%7; idx=encode(S); return float(Rbase + p@R21[idx])
results={}
for name,info in partners.items():
 t1=time.time(); D=info['D']; p=info['p']; Rbase=info['Rbase']; curref=info['current']; L=D.shape[1]; print('\n===',name,'L',L,'m',len(D),'U0',evalU(np.zeros((7,L),dtype=np.int64),D,p,Rbase),'current',curref,flush=True)
 # single-column exhaustive U[:,j]=c*tstar
 best_sc=(1e9,None,None); below=0; top=[]
 for j in range(L):
  # precompute p by y_j value
  z=D[:,j]; probs=[float(p[z==val].sum()) for val in range(7)]
  for c in range(1,7):
   # syndromes for U[:,j]=c*tstar: -c*y_j*tstar
   Rsum=0.0; R0=R21[0]; Rt=R21[int(encode(((-c)*tstar)%7))]; Rmt=R21[int(encode(((c)*tstar)%7))]
   # y_j values only0,1,6 in ternary; general values0..6
   for val in range(7):
    if probs[val]==0: continue
    s=(-c*val*tstar)%7; Rsum+=probs[val]*R21[int(encode(s))]
   val=Rbase+Rsum
   if val<best_sc[0]: best_sc=(val,j,c)
   if val<curref-1e-9: below+=1
   if len(top)<20 or val<top[-1][0]:
    top.append((val,j,c)); top.sort(); top=top[:20]
 print('singlecol best',best_sc,'below current',below,'sec',round(time.time()-t1,2),flush=True)
 # general search random + SA/hillclimb; U7xL
 rng=np.random.default_rng(20261296 + L); best=(best_sc[0],None)
 # reconstruct best U single col
 Ub=np.zeros((7,L),dtype=np.int64); Ub[:,best_sc[1]]=(tstar*best_sc[2])%7; best=(best_sc[0],Ub.copy())
 # random starting samples
 nevals=0
 for _ in range(600):
  U=rng.integers(0,P,size=(7,L)); v=evalU(U,D,p,Rbase); nevals+=1
  if v<best[0]-1e-14: best=(v,U.copy())
 # SA restarts
 for restart in range(6):
  if restart==0: curU=best[1].copy(); curv=best[0]
  else: curU=rng.integers(0,P,size=(7,L)); curv=evalU(curU,D,p,Rbase); nevals+=1
  maxst=1200 if L<=15 else (700 if L<=18 else 400)
  for st in range(maxst):
   U2=curU.copy(); typ=int(rng.integers(0,5))
   if typ==0:
    i=int(rng.integers(0,7)); j=int(rng.integers(0,L)); U2[i,j]=(U2[i,j]+int(rng.integers(1,7)))%7
   elif typ==1:
    j=int(rng.integers(0,L)); U2[:,j]=(int(rng.integers(1,7))*tstar)%7
   elif typ==2:
    j=int(rng.integers(0,L)); U2[:,j]=rng.integers(0,P,size=7)
   elif typ==3:
    i=int(rng.integers(0,7)); k=int(rng.integers(0,7));
    if i==k: k=(k+1)%7
    U2[i]=(U2[i]+int(rng.integers(1,7))*U2[k])%7
   else:
    j1=int(rng.integers(0,L)); j2=int(rng.integers(0,L)); U2[:,j1]=(U2[:,j1]+int(rng.integers(1,7))*U2[:,j2])%7
   v=evalU(U2,D,p,Rbase); nevals+=1; temp=.0004*(1-st/maxst)+2e-5
   if v<curv or rng.random()<math.exp(-(v-curv)/temp): curU=U2; curv=v
   if v<best[0]-1e-14: best=(v,U2.copy()); print('SA best',name,v,'sec',round(time.time()-t1,1),flush=True)
 print('general',name,'nevals',nevals,'best',best[0],'genuine',best[0]<curref-1e-9,'sec',round(time.time()-t1,2),flush=True)
 genuine=bool(best[0]<curref-1e-9)
 rec={'name':name,'L':L,'U0_Rphi':evalU(np.zeros((7,L),dtype=np.int64),D,p,Rbase),'current_ref':curref,'singlecol_best':{'Rphi':best_sc[0],'j':best_sc[1],'c':best_sc[2]},'singlecol_count_below_current':below,'singlecol_top20':[{'Rphi':v,'j':j,'c':c} for v,j,c in top],'general_best_Rphi':best[0],'general_best_U':best[1].tolist(),'general_evals':nevals,'genuine_lower':genuine,'seconds':round(time.time()-t1,2)}
 if genuine:
  # build K full and validate rank/hitting theorem; save rows
  U=best[1]; Kp=info['Kp']; r=Kp.shape[0]; Kfull=np.zeros((7+r,L+21),dtype=np.int64); Kfull[:7,:L]=U; Kfull[:7,L:]=K21; Kfull[7:,:L]=Kp
  rec['candidate_rank']=T.rank_mod(Kfull.tolist(),L+21); rec['K_rows']=Kfull.tolist(); rec['hitting_note']='triangular: if top coeff a!=0 then a*K21 hits; if a=0,b!=0 then b*Kpartner hits; K21,Kpartner fully hitting prior; all7^rank-1 nonzero hit'
  rec['delta_vs_current']=best[0]-curref
 results[name]=rec
 print('RESULT',name,'best',best[0],'genuine',genuine,flush=True)
 json.dump({'factors':{'K21':K21.tolist()},'R21spectrum_info':{'len':len(R21),'min':float(R21.min()),'zero':float(R21[0]),'argmin':[100989,17003]},'results':results,'seconds':round(time.time()-t0,1)},open(OUT/'01_multiU.json','w'),indent=2)
print('DONE sec',round(time.time()-t0,1),flush=True)
