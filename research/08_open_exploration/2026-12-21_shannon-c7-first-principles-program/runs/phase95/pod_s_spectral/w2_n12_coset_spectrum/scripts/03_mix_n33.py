#!/usr/bin/env python3
r"""Phase95 optional F2 n12 mix with n21 -> n33 candidate; formula R33=R21+sum_y p21(y)R12(-Uy)."""
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1
spec=json.load(open(OUT/'01_n12_coset_spectrum.json')); R12=np.array([z['Rphi_coset'] for z in spec['spectrum']],dtype=float)
d=json.load(open(root/'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json')); K21=np.array(d['n21_current_D7721']['K_rows'],dtype=np.int64)
# DM21
D10=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); D11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8); D10i=D10.astype(np.int16); D11i=D11.astype(np.int16)
NEG=np.zeros(7**7,dtype=np.int64); tt=np.arange(7**7,dtype=np.int64); pl=1
for _ in range(7): dg=tt%7; NEG+=((7-dg)%7)*pl; tt//=7; pl*=7
SL=np.zeros(len(D10),dtype=np.int64); SR=np.zeros(len(D11),dtype=np.int64)
for r in K21: SL=SL*7+((D10i@r[:10].astype(np.int16))%7); SR=SR*7+((D11i@r[10:].astype(np.int16))%7)
o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]; total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); D21=np.concatenate([D10[o[st+offs]].astype(np.int64),D11[np.repeat(idxR,cr)].astype(np.int64)],axis=1)
w21=U1**np.sum(D21!=0,axis=1); p21=w21/w21.sum(); r21=0.9468978101682346; r12_0=float(R12[0]); target33=1.5059860904577516
print('D21',len(D21),'p sum',p21.sum(),flush=True)
def encmat(V):
 V=np.mod(V,7); return (V[0]+7*V[1]+49*V[2]+343*V[3]).astype(np.int64)
def evalU(U):
 U=np.asarray(U,dtype=np.int64)%7; S=(-(U@D21.T))%7; idx=encmat(S); return float(r21+p21@R12[idx])
base0=evalU(np.zeros((4,21),dtype=np.int64)); print('U0 Rphi',base0,'target',target33,flush=True)
rng=np.random.default_rng(20261296); t0=time.time(); best=(base0,np.zeros((4,21),dtype=np.int64)); ev=0
# single-column exhaustive
bsc=(1e9,None,None,None); below=0; top=[]
for j in range(21):
 z=D21[:,j]; p0=float(p21[z==0].sum()); pp=float(p21[z==1].sum()); pm=float(p21[z==6].sum())
 for c in range(1,7):
  # vectorize t all2401 digits
  tcs=np.arange(2401); ct=np.empty((4,2401),dtype=np.int64); t=ct.copy()
  for q in range(4): ct[q]=(c*(tcs//(7**q)%7))%7
  idxp=encmat(ct); idxm=encmat((-ct)%7); vals=r21+p0*r12_0+pp*R12[idxm]+pm*R12[idxp]
  mn=int(np.argmin(vals)); below+=int(np.sum(vals<target33-1e-9))
  if vals[mn]<bsc[0]: bsc=(float(vals[mn]),j,c,mn)
  for tc in np.argsort(vals)[:3]: top.append((float(vals[tc]),j,c,int(tc)))
top.sort(); top=top[:10]
print('single-col best',bsc,'below33',below,flush=True)
# general random+SA
for _ in range(1200):
 U=rng.integers(0,P,size=(4,21)); v=evalU(U); ev+=1
 if v<best[0]-1e-14: best=(v,U.copy())
print('random best',best[0],flush=True)
for restart in range(5):
 curU=best[1].copy() if restart==0 else rng.integers(0,P,size=(4,21)); curv=evalU(curU); ev+=1
 for st in range(1200):
  U2=curU.copy(); typ=int(rng.integers(0,3))
  if typ==0:
   i=int(rng.integers(0,4)); j=int(rng.integers(0,21)); U2[i,j]=(U2[i,j]+int(rng.integers(1,7)))%7
  elif typ==1:
   j=int(rng.integers(0,21)); U2[:,j]=rng.integers(0,P,size=4)
  else:
   i=int(rng.integers(0,4)); k=int(rng.integers(0,4))
   if i==k: k=(k+1)%4
   U2[i]=(U2[i]+int(rng.integers(1,7))*U2[k])%7
  v=evalU(U2); ev+=1; temp=.0008*(1-st/1200)+2e-5
  if v<curv or rng.random()<math.exp(-(v-curv)/temp): curU=U2; curv=v
  if v<best[0]-1e-14: best=(v,U2.copy()); print('SA best',best[0],U2.tolist(),flush=True)
print('done best',best[0],'ev',ev,'sec',round(time.time()-t0,2),'genuine<target',best[0]<target33-1e-9,flush=True)
out={'R12_baseline':r12_0,'R21base':r21,'U0_Rphi':base0,'target33_current':target33,'single_col_best':{'Rphi':bsc[0],'j':bsc[1],'c':bsc[2],'tcode':bsc[3]},'below_count_single':below,'single_top10':[{'Rphi':v,'j':j,'c':c,'tcode':tc} for v,j,c,tc in top],'general':{'evals':ev,'best_Rphi':best[0],'best_U':best[1].tolist(),'seconds':round(time.time()-t0,2)},'genuine_lower_than_n33':bool(best[0]<target33-1e-9)}
json.dump(out,open(OUT/'03_mix_n33_search.json','w'),indent=2)
