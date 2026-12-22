#!/usr/bin/env python3
"""Phase 46: direct validation of D171 and double-edit negative-R2 n12 candidate using independent Phase36 stats."""
import importlib.util,itertools,json,math,os,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P36=os.path.abspath(os.path.join(HERE,'..','..','..','phase36','pod_s_spectral','w1_n21_direct','scripts','01_n21_products.py'))
spec=importlib.util.spec_from_file_location('p36',P36);p36=importlib.util.module_from_spec(spec);spec.loader.exec_module(p36);U1=p36.U1
base=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0]]
def rank7(M):
 M=np.array(M,dtype=int)%7;r=0
 for c in range(M.shape[1]):
  piv=next((i for i in range(r,M.shape[0]) if M[i,c]%7),None)
  if piv is None:continue
  M[[r,piv]]=M[[piv,r]];inv=pow(int(M[r,c]),-1,7);M[r]=M[r]*inv%7
  for i in range(M.shape[0]):
   if i!=r and M[i,c]%7:M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
  if r==M.shape[0]:break
 return r
co=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int8);D12=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8)
def verify(row3):
 K=np.array(base+[row3],dtype=int);vals=(co.astype(np.int16)@K)%7;z=np.all(vals==0,axis=1);bad=int(np.sum((~z)&(~np.any((vals==3)|(vals==4),axis=1))))
 mask=np.all((D12.astype(np.int16)@K.T)%7==0,axis=1);D=D12[mask];wt=np.sum(D!=0,axis=1);w=np.array([U1**int(x) for x in wt]);st=p36.stats(D,w,range(12),12)
 return K,{'rows':K.tolist(),'rank_mod7':rank7(K),'hitting_nonzero':int(np.sum(~z)),'hitting_bad':bad,'D_size':len(D),'Z':float(w.sum()),'weight_hist':{str(int(a)):int(np.sum(wt==a)) for a in sorted(set(wt.tolist()))},'stats':st}
out={}
for nm,row3 in [('D171',[0,0,0,0,0,0,5,0,0,1,2,3]),('D149_negative_double_edit',[0,0,0,0,0,0,5,5,0,1,2,3])]:
 out[nm]=verify(row3)[1]
out['invalid_note']='Other single/double edits with lower R2 in raw scan fail hitting (e.g. a5j4 hitting_bad12); among54 single a e_j+L only D171 hitting0; among48 double additions to D171 only b=5,k=7 hitting0 and gives R2<0.'
with open(os.path.join(OUT,'02_counterexample.json'),'w') as f:json.dump(out,f,indent=2)
print(json.dumps(out,indent=2)[:2500])
