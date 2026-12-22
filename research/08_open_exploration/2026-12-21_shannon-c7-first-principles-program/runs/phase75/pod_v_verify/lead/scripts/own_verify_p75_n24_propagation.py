#!/usr/bin/env python3
# Own Phase75 full verification n24 = current n21 FINAL structural D7633 K block_diag line(1,2,3): RREF/rank, chunked brute all7^8-1 nonzero, full direct MITM kernel box split12+12 over (0,1,6)^24, exact fast_stats; own line factor metrics and additivity checks.
import importlib.util,itertools,json,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[5];P=7
spec=importlib.util.spec_from_file_location('fs',ROOT/'runs/phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py');fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=pathlib.Path(__file__).resolve().parent.parent/'outputs'/'own_p75_n24_propagation_verify.json'
K21=np.array([[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],[0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],[0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],[0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]],dtype=np.int64)
K24=np.zeros((8,24),dtype=np.int64);K24[:7,:21]=K21;K24[7,21:]=[1,2,3];assert np.array_equal(K24[:7,21:],np.zeros((7,3),dtype=np.int64))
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
def full_mitm_box(R,nl):
 n=R.shape[1];nr=n-nl
 DL=np.array(list(itertools.product((0,1,6),repeat=nl)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=nr)),dtype=np.int8)
 SL=(DL.astype(np.int16)@R[:,:nl].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@R[:,nl:].T.astype(np.int16))%P
 ld={}
 for i,row in enumerate(SL.tolist()): ld.setdefault(tuple(row),[]).append(i)
 li=[];ri=[]
 for j,row in enumerate(SR.tolist()):
  need=tuple((-x)%P for x in row)
  if need in ld:
   for i in ld[need]: li.append(i);ri.append(j)
 D=np.concatenate([DL[np.array(li,dtype=np.int64)],DR[np.array(ri,dtype=np.int64)]],axis=1);return D
def metrics(D,n):
 wt=np.sum(D!=0,axis=1);w=np.array([u**int(x) for x in wt]);st=fs.stats_fast(D,w,n);hist={str(k):int(np.sum(wt==k)) for k in sorted(set(wt.tolist()))}
 out={k:float(st[k]) for k in ['R_phi','R2','R_J','R_full','E_a','target','C_full']};out['EC']=[float(x) for x in st['EC']];out['Z']=float(np.sum(w));out['hist']=hist;return out
t0=time.time();rk,R,piv=rank_rref(K24);tot,bad=hit_check(R);t1=time.time();D24=full_mitm_box(R,12);t2=time.time();m24=metrics(D24,24);t3=time.time()
# own line L=(1,2,3) factor: all d in {-1,0,1}^3 orthogonal to L mod7
DL=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int64);D3=DL[(DL@np.array([1,2,3],dtype=np.int64))%P==0];mL=metrics(D3,3)
res={'candidate':'n24 = current n21 FINAL structural D7633 K block_diag line(1,2,3); first7 rows padded3 zeros + row[0^21,1,2,3]','K24':K24.tolist(),'K24_input_equals_RREF':bool(np.array_equal(K24,R)),'RREF':R.tolist(),'rank':rk,'pivots':piv,'nonzero_checked':int(tot),'hitting_bad':bad,'D_direct_MITM':len(D24),'D_expected_7633x3':7633*3,'D_factor_L':len(D3),'L_rows':[[1,2,3]],'n24_metrics':m24,'line_metrics':mL,'seconds':{'brute':round(t1-t0,2),'mitm':round(t2-t1,2),'stats':round(t3-t2,2),'total':round(time.time()-t0,2)}}
res['additivity']={k:m24[k]-mL[k] for k in ['R_phi','R2','R_J','R_full','E_a','target']};res['additivity']['ln_Cfull']=float(np.log(m24['C_full']/mL['C_full']));res['additivity']['Cfull_product']=m24['C_full']/(mL['C_full']);res['additivity']['Z_product']=m24['Z']/(mL['Z']);res['additivity']['Rphi21_implied']=res['additivity']['R_phi'];res['additivity']['R2_21_implied']=res['additivity']['R2'];res['additivity']['RJ_21_implied']=res['additivity']['R_J'];res['additivity']['Rfull_21_implied']=res['additivity']['R_full'];res['additivity']['Ea_21_implied']=res['additivity']['E_a'];res['additivity']['target_21_implied']=res['additivity']['target']
OUT.write_text(json.dumps(res,indent=2)+'\n')
print('rank',rk,'pivots',piv,'input==RREF',res['K24_input_equals_RREF'],'hit',tot,bad,'D',len(D24),'expected',7633*3,'D_L',len(D3),'secs',res['seconds']);print('n24',{k:m24[k] for k in ['R_phi','R2','R_J','R_full','E_a','target','C_full','Z']});print('line',{k:mL[k] for k in ['R_phi','R2','R_J','R_full','E_a','target','C_full','Z']});print('additivity',res['additivity']);print('hist24',m24['hist']);print('wrote',OUT)
