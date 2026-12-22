#!/usr/bin/env python3
"""Independent Phase100 correction audit: verify PodV w4 disjoint spanning-basis cert binaries."""
import json,struct,hashlib,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
W=ROOT/'pod_v_verify/c7-v-w4/outputs'
OUT=Path(__file__).resolve().parents[1]/'outputs/audit_w4_disjoint_certs_by_podS.json'
u=0.5549581320873712
spec={'n21':(21,13,'D21.raw','n21_cert.bin'),'n24new':(24,14,'D24new.raw','n24_cert.bin'),'n30new':(30,19,'D30new.raw','n30_cert.bin')}
def rank7(M):
 A=np.array(M,dtype=np.int64)%7; r=0
 for c in range(A.shape[1]):
  piv=None
  for i in range(r,A.shape[0]):
   if A[i,c]: piv=i; break
  if piv is None: continue
  if piv!=r: A[[r,piv]]=A[[piv,r]]
  A[r]=(A[r]*pow(int(A[r,c]),-1,7))%7
  rows=np.nonzero(A[:,c])[0]; rows=rows[rows!=r]
  if len(rows): A[rows]=(A[rows]-A[rows,c][:,None]*A[r][None,:])%7
  r+=1
  if r==A.shape[0]: break
 return r
out={'auditor':'c7-pod-s lead','method':'independent recomputation from PodV w4 raw D and binary cert; no PodV verifier code reused','B':{}}
for name,(ncols,rdim,rawf,certf) in spec.items():
 t=time.time(); raw=np.fromfile(W/rawf,dtype=np.int8).astype(np.int64); D=raw.reshape(-1,ncols); N=len(D); Dm=D%7
 wt=(Dm!=0).sum(axis=1); powu=np.array([u**i for i in range(ncols+1)],float); w=powu[wt]; Z=float(w.sum()); pair=2*w/Z
 b=(W/certf).read_bytes(); nb,rd=struct.unpack('<ii',b[:8]); assert rd==rdim
 base=8; idx=np.frombuffer(b,dtype='<i4',count=nb*rd,offset=base).reshape(nb,rd).astype(np.int64); base+=4*nb*rd; mins=np.frombuffer(b,dtype='<f8',count=nb,offset=base).astype(float); assert base+8*nb==len(b)
 flat=idx.ravel(); inrange=bool(flat.min()>=0 and flat.max()<N); distinct=len(np.unique(flat))==len(flat)
 bad=[]; maxdiff=0.0
 for j in range(nb):
  ids=idx[j]
  if len(set(map(int,ids)))!=rdim: bad.append((int(j),'dupidx'))
  r=rank7(Dm[ids])
  if r!=rdim: bad.append((int(j),'rank',r))
  mm=float(pair[ids].min()); maxdiff=max(maxdiff,abs(mm-mins[j]))
 sm=float(np.sum(mins)); H=1-sm
 out['B'][name]={'ncols':ncols,'N':N,'unique_rows_in_D':int(len(np.unique(D,axis=0))),'weight_hist':{str(int(x)):int((wt==x).sum()) for x in np.unique(wt)},'Z':Z,'D_sha256':hashlib.sha256(raw.tobytes()).hexdigest(),'cert_sha256':hashlib.sha256(b).hexdigest(),'nbases':int(nb),'rankdim_cert':rdim,'all_indices_in_range':inrange,'all_rows_globally_disjoint':distinct,'unique_rows_total':int(len(np.unique(flat))),'all_bases_rank_dim':len(bad)==0,'bad':bad[:10],'maxdiff_mins':maxdiff,'sum_min_pair_mass':sm,'Hmax_restricted_upper':H,'P_nonzero_lower':sm,'seconds':round(time.time()-t,2)}
 out['B'][name]['matches_PodV_w4_receipt']=abs(H-json.load(open(W/'audit_phase100_cert_verify.json'))['B'][name]['Hmax_upper_bound'])<1e-14
 print(name,out['B'][name]['nbases'],'bad',out['B'][name]['bad'],'disjoint',distinct,'sum',sm,'H',H,'maxdiff',maxdiff,'sec',out['B'][name]['seconds'],flush=True)
json.dump(out,open(OUT,'w'),indent=2); print('saved',OUT)
