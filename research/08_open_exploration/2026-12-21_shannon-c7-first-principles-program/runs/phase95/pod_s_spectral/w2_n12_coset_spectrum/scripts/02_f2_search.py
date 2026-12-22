#!/usr/bin/env python3
r"""Phase95 F2 mixing K_new=[[U,K12],[K9,0]] B-first: Rphi21=R9+sum_y p9(y) R12(-U y) for y in D9."""
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
d=json.load(open(OUT/'01_n12_coset_spectrum.json')); R12=np.array([z['Rphi_coset'] for z in d['spectrum']],dtype=float)
K12=np.array(d['K12_rows'],dtype=np.int64); K9=np.array([[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],dtype=np.int64)
# D9 and weights
D9=np.array([r for r in itertools.product([0,1,6],repeat=9) if all((np.array(row)@np.array(r))%P==0 for row in K9)],dtype=np.int64)
w9=U1**np.sum(D9!=0,axis=1); p9=w9/w9.sum(); r9phi=0.41896528721804116; r12_0=R12[0]
print('D9',len(D9),'sum p',p9.sum(),'R12_0',r12_0,flush=True)
def encmat(V):
 V=np.mod(V,7); return (V[0]+7*V[1]+49*V[2]+343*V[3]).astype(np.int64)
def evalU(U):
 U=np.asarray(U,dtype=np.int64)%7; S=(-(U@D9.T))%7; idx=encmat(S); return float(r9phi+p9@R12[idx])
base0=evalU(np.zeros((4,9),dtype=np.int64)); print('U=0 Rphi',base0,'target n21 record .946897810168',flush=True)
# single-column exhaustive U[:,j]=c*t
cur=np.array([[0,0,3,0,0,6,0],[0,0,0,0,0,0,0],[0,0,0,0,0,0,0],[0,0,0,0,0,0,0]],dtype=np.int64) # placeholder just for shape
# compute for each j P0,Pplus,Pminus over y_j values 0,1,6
best_sc=(1e9,None,None,None); top=[]; below=0; vals_all=[]
for j in range(9):
 z=D9[:,j]; p0=float(p9[z==0].sum()); pp=float(p9[z==1].sum()); pm=float(p9[z==6].sum())
 for c in range(1,7):
  # target tcode vector: code digits ct; map by digits
  ct=np.array([[(c*int((tc//(7**q))%7))%7 for q in range(4)] for tc in range(2401)],dtype=np.int64).T
  idxp=encmat(ct); idxm=encmat((-ct)%7)
  vals=r9phi+p0*r12_0+pp*R12[idxm]+pm*R12[idxp] # y=1 -> -ct ; y=6(-1)-> +ct
  mn=int(np.argmin(vals)); below+=int(np.sum(vals<.9468978101681191-1e-9))
  if vals[mn]<best_sc[0]: best_sc=(float(vals[mn]),j,c,mn)
  order=np.argsort(vals)[:5]
  for tc in order: top.append((float(vals[tc]),j,c,int(tc)))
top.sort(); top=top[:20]
print('single-col best',best_sc,'below target',below,flush=True)
# general U random + SA
rng=np.random.default_rng(20261295); t0=time.time(); best=(base0,np.zeros((4,9),dtype=np.int64)); rand_best=best; evals=0
for _ in range(2500):
 U=rng.integers(0,P,size=(4,9)); v=evalU(U); evals+=1
 if v<best[0]-1e-14: best=(v,U.copy())
 if v<rand_best[0]-1e-14: rand_best=(v,U.copy())
print('random done',evals,'best',best[0],'sec',round(time.time()-t0,2),flush=True)
# local/SA hillclimb from best and random starts
for restart in range(8):
 if restart==0: curU=best[1].copy(); curv=best[0]
 else:
  curU=rng.integers(0,P,size=(4,9)); curv=evalU(curU); evals+=1
 for st in range(1500):
  U2=curU.copy(); mode=int(rng.integers(0,4))
  if mode<3:
   i=int(rng.integers(0,4)); j=int(rng.integers(0,9)); U2[i,j]=(U2[i,j]+int(rng.integers(1,7)))%7
  elif mode==3:
   # column replacement or row combo
   if rng.random()<0.5:
    j=int(rng.integers(0,9)); U2[:,j]=rng.integers(0,P,size=4)
   else:
    i=int(rng.integers(0,4)); k=int(rng.integers(0,4))
    if i==k: k=(k+1)%4
    c=int(rng.integers(1,7)); U2[i]=(U2[i]+c*U2[k])%7
  v=evalU(U2); evals+=1; temp=.0008*(1-st/1500)+2e-5
  if v<curv or rng.random()<math.exp(-(v-curv)/temp): curU=U2; curv=v
  if v<best[0]-1e-14: best=(v,U2.copy()); print('SA best',best[0],U2.tolist(),flush=True)
print('SA done evals',evals,'best',best[0],'sec',round(time.time()-t0,2),flush=True)
# Check any genuine lower than current n21 .9468978101681191 (allow ref)
genuine=best[0] < .9468978101681191-1e-9
out={'R12_baseline':float(R12[0]),'R9base':r9phi,'U0_Rphi':base0,'current_n21_record_ref':.9468978101681191,'single_col_best':{'Rphi':best_sc[0],'j':best_sc[1],'c':best_sc[2],'tcode':best_sc[3]},'single_col_count_below_record':below,'single_col_top20':[{'Rphi':v,'j':j,'c':c,'tcode':tc} for v,j,c,tc in top],'general_search':{'evals':evals,'best_Rphi':best[0],'best_U':best[1].tolist(),'random_best_Rphi':rand_best[0],'random_best_U':rand_best[1].tolist(),'seconds':round(time.time()-t0,2)},'genuine_lower_than_current_n21':bool(genuine)}
json.dump(out,open(OUT/'02_f2_search.json','w'),indent=2); print('saved genuine',genuine,flush=True)
