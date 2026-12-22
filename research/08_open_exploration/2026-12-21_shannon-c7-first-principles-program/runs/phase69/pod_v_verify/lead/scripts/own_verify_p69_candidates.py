#!/usr/bin/env python3
# Own Phase69 generic n18 candidate verifier: snapshot current PodE w2 states/best_known; rank/RREF, chunked brute all117648 nonzero, MITM box D split9+9, exact own stats; records K,file mtime, metrics/hist/EC.
import importlib.util,itertools,json,pathlib,time,hashlib,os,datetime
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[5]; RUN=ROOT/'runs/phase69'; P=7
P52=ROOT/'runs/phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py'
spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=pathlib.Path(__file__).resolve().parent.parent/'outputs'/'own_p69_snapshot_verify.json'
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
def hit(R,rk):
 total=P**rk-1;bad=0
 for start in range(1,total+1,300000):
  end=min(total+1,start+300000);idx=np.arange(start,end,dtype=np.int64);coeff=np.empty((len(idx),rk),dtype=np.int64)
  for j in range(rk-1,-1,-1): coeff[:,j]=idx%P;idx//=P
  V=coeff@R%P;bad+=int(np.sum(~np.any((V==3)|(V==4),axis=1)))
 return total,bad
def D_mitm(R):
 n=R.shape[1];nl=n//2;nr=n-nl
 DL=np.array(list(itertools.product((0,1,6),repeat=nl)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=nr)),dtype=np.int8)
 SL=(DL.astype(np.int16)@R[:,:nl].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@R[:,nl:].T.astype(np.int16))%P
 ld={}
 for i,row in enumerate(SL.tolist()): ld.setdefault(tuple(row),[]).append(i)
 li=[];ri=[]
 for j,row in enumerate(SR.tolist()):
  need=tuple((-x)%P for x in row)
  if need in ld:
   for i in ld[need]: li.append(i);ri.append(j)
 D=np.concatenate([DL[np.array(li,dtype=np.int64)],DR[np.array(ri,dtype=np.int64)]],axis=1);wt=np.sum(D!=0,axis=1)
 return D,wt
def ev(K):
 K=np.array(K,dtype=np.int64);t0=time.time();rk,R=rank_rref(K);tot,bad=hit(R,rk);D,wt=D_mitm(R);w=np.array([u**int(x) for x in wt]);st=fs.stats_fast(D,w,K.shape[1]);rec={'K':np.array(K).tolist(),'n':K.shape[1],'rank':rk,'RREF':R.tolist(),'nonzero_checked':int(tot),'hitting_bad':bad,'D':len(D),'weight_hist':{str(k):int(np.sum(wt==k)) for k in sorted(set(wt.tolist()))},'seconds':round(time.time()-t0,2)};rec.update({k:float(st[k]) for k in ['R_phi','R2','R_J','R_full','E_a','target','C_full']});rec['EC']=[float(x) for x in st['EC']];return rec
wdir=RUN/'pod_e_entropy/members/c7-e-w2/outputs'
sources=[('w8_state.json','best'),('best_known.json',None),('w9_state.json','best'),('w0_state.json','best')]
out={'generated_local':datetime.datetime.now().isoformat(timespec='seconds'),'sources':{},'evaluated_unique':{},'method':'own generic rank/RREF, chunked brute all117648 nonzero, MITM box split9+9 D, prior verified fast_stats exact; snapshot witness records with mtime/hash.'}
seen={}
for fn,key in sources:
 p=wdir/fn
 if not p.exists(): continue
 d=json.load(open(p)); b=d.get(key,{}) if key else d; K=b.get('K',b.get('key'))
 if K is None: continue
 kh=hashlib.sha256(json.dumps(np.array(K).tolist(),separators=(',',':')).encode()).hexdigest(); mt=datetime.datetime.fromtimestamp(os.path.getmtime(p)).strftime('%H:%M:%S');src={'mtime':mt,'sha256_K':kh,'state_Rphi':b.get('R_phi'),'state_D':b.get('D'),'state_R2':b.get('R2'),'K':np.array(K).tolist()}
 out['sources'][fn]=src
 if kh in seen: res=seen[kh];src['evaluated_key']=res['evaluated_key'];src['matches_earlier_same_K']=res['file'];continue
 nm='cand_'+kh[:10];rec=ev(K);rec['file']=fn;rec['mtime']=mt;rec['K_sha256']=kh;rec['state_Rphi']=b.get('R_phi');rec['state_D']=b.get('D');rec['state_R2']=b.get('R2');out['evaluated_unique'][nm]=rec;seen[kh]={'evaluated_key':nm,'file':fn};src['evaluated_key']=nm
 print(fn,'m',mt,'state',b.get('R_phi'),'D',b.get('D'),'own',rec['R_phi'],'D',rec['D'],'rank',rec['rank'],'piv',[i for i,r in enumerate(rec['RREF']) if any(r)],'bad',rec['hitting_bad'],'R2',rec['R2'],'sec',rec['seconds'],flush=True)
# write incremental after each eval recompute? simple final
OUT.write_text(json.dumps(out,indent=2)+'\n');print('wrote',OUT)
