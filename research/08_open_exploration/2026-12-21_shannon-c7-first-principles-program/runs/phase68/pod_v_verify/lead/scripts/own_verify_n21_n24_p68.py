#!/usr/bin/env python3
# Own lead Phase68 audit: build block-diag products from verified canonical RREF factors; independent rank, chunked brute hitting all nonzero, MITM box D, prior verified fast_stats, additive sums.
import importlib.util,itertools,json,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[5]
P52=ROOT/'runs/phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py'
spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=pathlib.Path(__file__).resolve().parent.parent/'outputs'/'own_n21_n24_p68_recheck.json';P=7
K15=np.array([[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]],dtype=np.int64)
K6=np.array([[1,0,3,4,6,2],[0,1,0,3,2,0]],dtype=np.int64)
K9=np.array([[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
def blockdiag(A,B):
 m,n=A.shape;p,q=B.shape;Z=np.zeros((m+p,n+q),dtype=np.int64);Z[:m,:n]=A;Z[m:,n:]=B;return Z
K21=blockdiag(K15,K6);K24=blockdiag(K15,K9)
def rank_rref(K):
 A=np.array(K,dtype=np.int64)%P;m,n=A.shape;rr=0
 for c in range(n):
  piv=None
  for r in range(rr,m):
   if int(A[r,c])%P: piv=r;break
  if piv is None: continue
  A[[rr,piv]]=A[[piv,rr]];inv=pow(int(A[rr,c]),-1,P);A[rr]=(A[rr]*inv)%P
  for r in range(m):
   if r!=rr and A[r,c]%P: A[r]=(A[r]-int(A[r,c])*A[rr])%P
  rr+=1
  if rr==m: break
 return rr,A
def hit_check(K):
 rk,R=rank_rref(K);total=P**rk-1;bad=0
 for start in range(1,total+1,200000):
  end=min(total+1,start+200000);idx=np.arange(start,end,dtype=np.int64);coeff=np.empty((len(idx),rk),dtype=np.int64)
  for j in range(rk-1,-1,-1): coeff[:,j]=idx%P;idx//=P
  V=coeff@R%P;bad+=int(np.sum(~np.any((V==3)|(V==4),axis=1)))
 return rk,R,total,bad
def D_mitm_box(K):
 n=K.shape[1];nL=n//2;nR=n-nL
 DL=np.array(list(itertools.product((0,1,6),repeat=nL)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=nR)),dtype=np.int8)
 SL=(DL.astype(np.int16)@K[:,:nL].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,nL:].T.astype(np.int16))%P
 ld={}
 for i,row in enumerate(SL.tolist()): ld.setdefault(tuple(row),[]).append(i)
 li=[];ri=[]
 for j,row in enumerate(SR.tolist()):
  need=tuple((-x)%P for x in row)
  if need in ld:
   for i in ld[need]: li.append(i);ri.append(j)
 D=np.concatenate([DL[np.array(li,dtype=np.int64)],DR[np.array(ri,dtype=np.int64)]],axis=1);wt=np.sum(D!=0,axis=1)
 return D,wt
out={'method':'own independent blockdiag from canonical factors; Gaussian rank/RREF; chunked brute all nonzero coefficients; full MITM box D split floor(n/2); prior verified phase52 fast_stats exact; additive factor sums.','factors':{},'products':{}}
F={}
for nm,K in [('n15final',K15),('K6min',K6),('n9C1',K9)]:
 t0=time.time();rk,R=rank_rref(K);_,_,tot,bad=hit_check(R);D,wt=D_mitm_box(R);w=np.array([u**int(x) for x in wt]);st=fs.stats_fast(D,w,K.shape[1]);rec={'K':K.tolist(),'n':K.shape[1],'rank':rk,'RREF':R.tolist(),'nonzero_checked':int(tot),'hitting_bad':bad,'D':len(D),'weight_hist':{str(k):int(np.sum(wt==k)) for k in sorted(set(wt.tolist()))},'seconds':round(time.time()-t0,2)};rec.update({k:float(st[k]) for k in ['R_phi','R2','R_J','R_full','E_a','target','C_full']});rec['EC']=[float(x) for x in st['EC']];F[nm]=rec;out['factors'][nm]=rec;print(nm,'rank',rk,'D',len(D),'hit',tot,bad,'Rphi',rec['R_phi'],'sec',rec['seconds'],flush=True)
for nm,K,parts in [('n21_n15xorK6min',K21,['n15final','K6min']),('n24_n15xorn9C1',K24,['n15final','n9C1'])]:
 t0=time.time();rk,R=rank_rref(K);_,_,tot,bad=hit_check(R);D,wt=D_mitm_box(R);w=np.array([u**int(x) for x in wt]);st=fs.stats_fast(D,w,K.shape[1]);rec={'K':K.tolist(),'n':K.shape[1],'rank':rk,'RREF':R.tolist(),'nonzero_checked':int(tot),'hitting_bad':bad,'D':len(D),'weight_hist':{str(k):int(np.sum(wt==k)) for k in sorted(set(wt.tolist()))},'seconds':round(time.time()-t0,2)};rec.update({k:float(st[k]) for k in ['R_phi','R2','R_J','R_full','E_a','target','C_full']});rec['EC']=[float(x) for x in st['EC']];out['products'][nm]=rec
 add={k:sum(F[p][k] for p in parts) for k in ['R_phi','R2','R_J','R_full','E_a','target']};cf=1
 for p in parts: cf*=F[p]['C_full']
 add['C_full']=cf;rec['additive']=add;rec['direct_minus_additive']={k:rec[k]-add[k] for k in add};print(nm,'rank',rk,'D',len(D),'hit',tot,bad,'Rphi',rec['R_phi'],'R2',rec['R2'],'RJ',rec['R_J'],'Rfull',rec['R_full'],'Ea',rec['E_a'],'target',rec['target'],'Cfull',rec['C_full'],'sec',rec['seconds'],flush=True);print(' additive diff',rec['direct_minus_additive'],flush=True)
OUT.write_text(json.dumps(out,indent=2)+'\n');print('wrote',OUT)
