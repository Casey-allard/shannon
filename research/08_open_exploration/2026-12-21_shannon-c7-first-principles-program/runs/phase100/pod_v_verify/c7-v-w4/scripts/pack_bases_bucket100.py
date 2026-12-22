#!/usr/bin/env python3
import os,sys,json,time,hashlib
import numpy as np
MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
D21=A.build_D_mitm(K21).astype(np.int16); D24=np.load(MY+'/outputs/_phase100_D24new.npy'); D30=np.load(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/candidate94_Dnew.npy').astype(np.int16)
with open(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_A0_dec.json') as f: u=float(json.load(f)['u'])
def add_basis(piv,y):
 y=y.astype(np.int64)%7
 for col,br in piv.items():
  if y[col]!=0: y=(y-br*y[col])%7
 nz=np.nonzero(y)[0]
 if len(nz)==0: return None
 col=int(nz[0]); inv=pow(int(y[col]),-1,7); y=(y*inv)%7; return col,y
out={'phase':100,'u':u,'B':{}}
for nm,D,dim,target,wcap in [('n21',D21,13,0.10,99),('n24new',D24,14,0.10,99),('n30new',D30,19,0.07,17)]:
 t0=time.time(); wt=np.sum(D!=0,axis=1).astype(int); w=u**wt.astype(float); Z=float(w.sum()); buckets={}
 for ww in sorted(int(x) for x in np.unique(wt)):
  if ww==0 or ww>wcap: continue
  buckets[ww]=list(np.nonzero(wt==ww)[0].tolist())
 bases=[]; sum_bound=0.0
 for bi in range(2500):
  piv={}; rows=[]; minpair=1.0; newb={k:[] for k in buckets}
  # iterate weights ascending; for each bucket process until basis full; dependent rows kept in newb; unscanned copied
  full=False
  for ww in sorted(buckets):
   if full: newb[ww].extend(buckets[ww]); continue
   rowlist=buckets[ww]
   for pos,idx in enumerate(rowlist):
    if len(rows)==dim:
     newb[ww].extend(rowlist[pos:]); full=True; break
    res=add_basis(piv,D[idx])
    if res is not None:
     col,row=res; piv[col]=row; rows.append(int(idx)); minpair=min(minpair,float(2*u**int(wt[idx])/Z))
    else: newb[ww].append(int(idx))
  buckets=newb
  if len(rows)<dim: break
  bases.append({'rows':rows,'min_pair':minpair,'max_w':max(int(wt[i]) for i in rows)}); sum_bound+=minpair
  if sum_bound>target: break
 digest=hashlib.sha256(json.dumps([[b['rows'],repr(b['min_pair'])] for b in bases],separators=(',',':')).encode()).hexdigest(); out['B'][nm]={'N':int(len(D)),'n':D.shape[1],'dim_eff':dim,'Z':Z,'n_bases':len(bases),'sum_min_pair_lower_bound':float(sum_bound),'Hmax_upper_bound':float(1-sum_bound),'max_w_used':max(b['max_w'] for b in bases),'wcap':wcap,'certificate_sha256':digest,'bases':bases}; print('PACK',nm,'bases',len(bases),'sum',sum_bound,'Hbound',1-sum_bound,'maxw',out['B'][nm]['max_w_used'],'remaining',sum(len(v) for v in buckets.values()),'sec',round(time.time()-t0,2),flush=True)
json.dump(out,open(MY+'/outputs/audit_phase100_pack_bases.json','w'),indent=1); print('DONE')
