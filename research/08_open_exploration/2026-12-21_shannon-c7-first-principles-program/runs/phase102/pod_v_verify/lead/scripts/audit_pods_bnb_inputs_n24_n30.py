#!/usr/bin/env python3
"""Independent lead validation of PodE w1 exported BnB inputs for n24new,n30new vs raw D from Phase100 w4."""
import numpy as np,json,hashlib,time
from pathlib import Path
R=Path(__file__).resolve().parents[5]; E=R/'runs/phase101/pod_e_entropy/members/c7-e-w1/outputs'; OUT=R/'runs/phase102/pod_v_verify/lead/outputs'; inv7=np.array([0,1,4,5,2,3,6]); t0=time.time(); out={}
spec={'n24new':(24,14,22755,11377,10.509473441956600183),'n30new':(30,19,355543,177771,18.92239902041132303)}
for name,(ncols,d,N,Np,Z) in spec.items():
 raw=np.fromfile(R/'runs/phase100/pod_v_verify/c7-v-w4/outputs'/f'D{name}.raw'.replace('Dn','D'),dtype=np.int8).astype(np.int16)%7; D=raw.reshape(-1,ncols); wt_raw=(D!=0).sum(1)
 f=np.load(E/f'pairs_{name}.npz'); z=f['z'].astype(np.int64)%7; wtp=f['wt']; q=f['q']; Y=np.load(E/f'ambient_{name}.npz')['Y'].astype(np.int16)%7
 # parse bib
 with open(E/f'bib_{name}.txt') as fh:
  hdr=fh.readline().split(); nameh=hdr[0]; dh=int(hdr[1]); Np_h=int(hdr[2]); nb=int(hdr[3]); bidx=list(map(int,fh.readline().split())); cnt=list(map(int,fh.readline().split())); lam=np.zeros((Np_h,dh),dtype=np.int64); wts=np.zeros(Np_h,dtype=np.int64); row=0
  for k in range(1,dh+1):
   for i in range(cnt[k-1]):
    a=list(map(int,fh.readline().split())); lam[row,:k]=a[:k]; wts[row]=a[k]; row+=1
 meta=json.load(open(E/f'bib_{name}_meta.json')); B=np.array(meta['basis'],dtype=np.int64)%7
 A=np.hstack([B%7,np.eye(d,dtype=np.int64)])
 for c in range(d):
  nz=np.flatnonzero(A[c:,c]); pr=c+int(nz[0]);
  if pr!=c:A[[c,pr]]=A[[pr,c]]
  A[c]=(A[c]*int(inv7[int(A[c,c])]))%7
  for i in range(d):
   if i!=c and A[i,c]:A[i]=(A[i]-int(A[i,c])*A[c])%7
 Binv=A[:,d:]; lamz=(z@Binv)%7
 def rowset(M): return {r.tobytes() for r in np.ascontiguousarray(M.astype(np.uint8))}
 lam_ok=rowset(lam)==rowset(lamz); z_ok=rowset((lam@B)%7)==rowset(z)
 Yp=np.vstack([Y,(-Y)%7]); Yboth=rowset(Yp); rawset=rowset(D); zero=bytes(ncols); matched=Yboth|{zero}==rawset and len(Yboth)==N-1
 wtfromY=(Y!=0).sum(1).astype(np.int64); wtok=np.array_equal(wtfromY,wtp); wh_bib={int(k):int(v) for k,v in zip(*np.unique(wts,return_counts=True))}; wh_raw={int(k):int(v//2) for k,v in zip(*np.unique(wt_raw[wt_raw>0],return_counts=True))}; whok=wh_bib==wh_raw
 qrec=np.array([2*np.float64(.5549581320873711914221948710)**int(w)/np.float64(Z) for w in wtp]); qdiff=float(np.max(np.abs(q-qrec))); qb=np.array([2*np.float64(.5549581320873711914221948710)**int(w)/np.float64(Z) for w in wts]); qsort=float(np.max(np.abs(np.sort(qb)-np.sort(q))))
 r={'N':int(N),'pairs':int(Np),'d':d,'nb_basis':nb,'Z':Z,'basis_indices':bidx,'depth_counts':cnt,'sum_depth_counts':int(sum(cnt)),'basis_invertible':bool(np.array_equal((B@Binv)%7,np.eye(d,dtype=np.int64))),'all_lam_distinct':len(rowset(lam))==Np_h,'lam_set_equals_zBinv':bool(lam_ok),'zset_recovered_lamB':bool(z_ok),'ambient_plusminus_plus_zero_matches_all_raw_D':bool(matched),'ambient_unique':len(Yboth),'wt_from_ambient_matches_pairs_wt':bool(wtok),'wt_hist_matches_raw_nonzero_counts_half':bool(whok),'max_abs_q_pairs_vs_formula':qdiff,'max_abs_sorted_qbib_vs_qpairs':qsort,'q_sum_pairs':float(q.sum()),'expected_qsum':float(1-1/Z)}; r['input_valid']=bool(all(r[k] for k in ['basis_invertible','all_lam_distinct','lam_set_equals_zBinv','zset_recovered_lamB','ambient_plusminus_plus_zero_matches_all_raw_D','wt_from_ambient_matches_pairs_wt','wt_hist_matches_raw_nonzero_counts_half']) and qdiff<1e-14 and qsort<1e-14); out[name]=r; print(name,{k:v for k,v in r.items() if k!='depth_counts'},flush=True)
out['seconds']=time.time()-t0; OUT.joinpath('independent_bnb_input_validation_n24_n30.json').write_text(json.dumps(out,indent=2)+'\n'); print('sha',hashlib.sha256(OUT.joinpath('independent_bnb_input_validation_n24_n30.json').read_bytes()).hexdigest())
