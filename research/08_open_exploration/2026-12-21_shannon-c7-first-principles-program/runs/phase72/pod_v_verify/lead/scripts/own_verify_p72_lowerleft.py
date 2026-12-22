#!/usr/bin/env python3
# Own Phase72 audit PodS w2 03_ll_records K21/K24: full RREF/rank, chunked brute all nonzero, full MITM kernel box split floor(n/2), exact fast_stats; flag undercounted D.
import importlib.util,itertools,json,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[5];P=7
spec=importlib.util.spec_from_file_location('fs',ROOT/'runs/phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py');fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=pathlib.Path(__file__).resolve().parent.parent/'outputs'/'own_p72_lowerleft_verify.json'
REC=ROOT/'runs/phase72/pod_s_spectral/w2_orders_edits/outputs/03_ll_records.json'; rec=json.load(open(REC))
def rank_rref(K):
 A=np.array(K,dtype=np.int64)%P;m,n=A.shape;rr=0;piv=[]
 for c in range(n):
  pivrow=None
  for r in range(rr,m):
   if int(A[r,c])%P: pivrow=r;break
  if pivrow is None: continue
  A[[rr,pivrow]]=A[[pivrow,rr]];inv=pow(int(A[rr,c]),-1,P);A[rr]=(A[rr]*inv)%P
  for r in range(m):
   if r!=rr and A[r,c]%P: A[r]=(A[r]-int(A[r,c])*A[rr])%P
  piv.append(c);rr+=1
  if rr==m: break
 return rr,A,piv
def hit_check(R):
 rk=R.shape[0];total=P**rk-1;bad=0
 for start in range(1,total+1,300000):
  end=min(total+1,start+300000);idx=np.arange(start,end,dtype=np.int64);coeff=np.empty((len(idx),rk),dtype=np.int64)
  for j in range(rk-1,-1,-1): coeff[:,j]=idx%P;idx//=P
  V=coeff@R%P;bad+=int(np.sum(~np.any((V==3)|(V==4),axis=1)))
 return total,bad
def D_mitm_box(K):
 n=K.shape[1];nl=n//2;nr=n-nl
 DL=np.array(list(itertools.product((0,1,6),repeat=nl)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=nr)),dtype=np.int8)
 SL=(DL.astype(np.int16)@K[:,:nl].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,nl:].T.astype(np.int16))%P
 ld={}
 for i,row in enumerate(SL.tolist()): ld.setdefault(tuple(row),[]).append(i)
 li=[];ri=[]
 for j,row in enumerate(SR.tolist()):
  need=tuple((-x)%P for x in row)
  if need in ld:
   for i in ld[need]: li.append(i);ri.append(j)
 D=np.concatenate([DL[np.array(li,dtype=np.int64)],DR[np.array(ri,dtype=np.int64)]],axis=1);wt=np.sum(D!=0,axis=1)
 return D,wt,nl,nr,len(li)
out={'source':str(REC),'method':'own full kernel MITM box split floor(n/2) over all (0,1,6)^n; RREF independent; chunked brute all nonzero; prior verified phase52 fast_stats exact','candidates':{}}
for key,nm in [('n21_new_record_lower_left','n21'),('n24_new_record_lower_left','n24')]:
 r=rec[key];K=np.array(r['K21_rows'] if nm=='n21' else r['K24_rows'],dtype=np.int64);t0=time.time();rk,R,piv=rank_rref(K);tot,bad=hit_check(R);D,wt,nl,nr,nmatch=D_mitm_box(R);w=np.array([u**int(x) for x in wt]);st=fs.stats_fast(D,w,K.shape[1]);res={'reported_D':r.get('D'),'reported_Rphi':r.get('Rphi'),'reported_R2':r.get('R2'),'reported_RJ':r.get('RJ'),'reported_Rfull':r.get('Rfull'),'K':K.tolist(),'rank':rk,'RREF':R.tolist(),'pivots':piv,'nonzero_checked':int(tot),'hitting_bad':bad,'D_full_kernel':len(D),'D_delta_vs_reported':len(D)-int(r.get('D')),'weight_hist':{str(k):int(np.sum(wt==k)) for k in sorted(set(wt.tolist()))},'seconds':round(time.time()-t0,2)}
 res.update({k:float(st[k]) for k in ['R_phi','R2','R_J','R_full','E_a','target','C_full']});res['EC']=[float(x) for x in st['EC']];out['candidates'][nm]=res
 print(nm,'reported D',r.get('D'),'actual D',len(D),'delta',len(D)-int(r.get('D')),'rank',rk,'pivots',piv,'hit',tot,bad,'Rphi',res['R_phi'],'R2',res['R2'],'RJ',res['R_J'],'Rfull',res['R_full'],'sec',res['seconds'],flush=True)
OUT.write_text(json.dumps(out,indent=2)+'\n');print('wrote',OUT)
