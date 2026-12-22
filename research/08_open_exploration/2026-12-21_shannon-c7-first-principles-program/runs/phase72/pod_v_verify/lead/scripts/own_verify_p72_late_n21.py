#!/usr/bin/env python3
# Own Phase72 late PodE w1 n21 candidate: full independent RREF/rank, chunked brute all nonzero hitting, full MITM kernel box split10+11 over all (0,1,6)^21, exact stats; no factor/additivity assumption.
import importlib.util,itertools,json,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[5];P=7
spec=importlib.util.spec_from_file_location('fs',ROOT/'runs/phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py');fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=pathlib.Path(__file__).resolve().parent.parent/'outputs'/'own_p72_late_n21_verify.json'
SRC=ROOT/'runs/phase72/pod_e_entropy/members/c7-e-w1/outputs/final_best_candidate.json'; d=json.load(open(SRC));K=np.array(d['best']['K'],dtype=np.int64)
def rank_rref(K):
 A=np.array(K,dtype=np.int64)%P;m,n=A.shape;rr=0;piv=[]
 for c in range(n):
  pr=None
  for r in range(rr,m):
   if int(A[r,c])%P: pr=r;break
  if pr is None: continue
  A[[rr,pr]]=A[[pr,rr]];inv=pow(int(A[rr,c]),-1,P);A[rr]=(A[rr]*inv)%P
  for r in range(m):
   if r!=rr and A[r,c]%P: A[r]=(A[r]-int(A[r,c])*A[rr])%P
  piv.append(c);rr+=1
  if rr==m: break
 return rr,A,piv
def hit_check(R):
 rk=R.shape[0];total=P**rk-1;bad=0
 for start in range(1,total+1,300000):
  end=min(total+1,start+300000);idx=np.arange(start,end,dtype=np.int64);coef=np.empty((len(idx),rk),dtype=np.int64)
  for j in range(rk-1,-1,-1): coef[:,j]=idx%P;idx//=P
  V=coef@R%P;bad+=int(np.sum(~np.any((V==3)|(V==4),axis=1)))
 return total,bad
t0=time.time();rk,R,piv=rank_rref(K);tot,bad=hit_check(R);n=R.shape[1];nl=10;nr=11
DL=np.array(list(itertools.product((0,1,6),repeat=nl)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=nr)),dtype=np.int8)
SL=(DL.astype(np.int16)@R[:,:nl].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@R[:,nl:].T.astype(np.int16))%P
ld={}
for i,row in enumerate(SL.tolist()): ld.setdefault(tuple(row),[]).append(i)
li=[];ri=[]
for j,row in enumerate(SR.tolist()):
 need=tuple((-x)%P for x in row)
 if need in ld:
  for i in ld[need]: li.append(i);ri.append(j)
D=np.concatenate([DL[np.array(li,dtype=np.int64)],DR[np.array(ri,dtype=np.int64)]],axis=1);wt=np.sum(D!=0,axis=1);w=np.array([u**int(x) for x in wt]);st=fs.stats_fast(D,w,n)
hist={str(k):int(np.sum(wt==k)) for k in sorted(set(wt.tolist()))}
res={'source':str(SRC),'member':d.get('member'),'flags':{k:d.get(k) for k in ['best_equals_baseline','improved_over_baseline','improved_over_brief','delta_R_phi_vs_baseline','delta_R_phi_vs_brief']},'reported':{k:d['best'].get(k) for k in ['rank','pivots','hit_bad','D','R_phi','R2','R_J','R_full','E_a','target','C_full','Z']},'K':K.tolist(),'rank':rk,'RREF':R.tolist(),'pivots':piv,'input_equals_RREF':bool(np.array_equal(K,R)),'nonzero_checked':int(tot),'hitting_bad':bad,'D_full_kernel':len(D),'weight_hist':hist,'Z':float(np.sum(w)),'seconds':round(time.time()-t0,2)}
res.update({k:float(st[k]) for k in ['R_phi','R2','R_J','R_full','E_a','target','C_full']});res['EC']=[float(x) for x in st['EC']];res['direct_vs_reported']={k:res[k]-float(d['best'][k]) for k in ['R_phi','R2','R_J','R_full','E_a','target','C_full','Z']}
OUT.write_text(json.dumps(res,indent=2)+'\n')
print('rank',rk,'pivots',piv,'input==RREF',res['input_equals_RREF'],'hit',tot,bad,'D',len(D),'hist sum',sum(hist.values()),'Z',res['Z'],'sec',res['seconds']);print({k:res[k] for k in ['R_phi','R2','R_J','R_full','E_a','target','C_full']});print('diff',res['direct_vs_reported']);print('hist',hist);print('wrote',OUT)
