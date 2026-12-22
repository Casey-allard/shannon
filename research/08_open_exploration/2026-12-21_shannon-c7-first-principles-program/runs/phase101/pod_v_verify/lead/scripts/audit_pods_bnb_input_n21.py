#!/usr/bin/env python3
"""Independent lead validation of PodE w1 exported BnB input bib_n21.txt vs raw D21."""
import numpy as np,json,hashlib
from pathlib import Path
R=Path(__file__).resolve().parents[5]; P101=R/'runs/phase101'; E=P101/'pod_e_entropy/members/c7-e-w1/outputs'; OUT=P101/'pod_v_verify/lead/outputs'; t=[]
# raw authoritative D21 and pair arrays
raw=np.fromfile(R/'runs/phase100/pod_v_verify/c7-v-w4/outputs/D21.raw',dtype=np.int8).astype(np.int64); D=raw.reshape(-1,21)%7; N=len(D); wt_raw=(D!=0).sum(1)
f=np.load(E/'pairs_n21.npz'); z=f['z'].astype(np.int64)%7; wtp=f['wt']; q=np.load(E/'ambient_n21.npz')['q']; Y=np.load(E/'ambient_n21.npz')['Y'].astype(np.int64)%7
# parse bib n21
lines=(E/'bib_n21.txt').read_text().splitlines(); hdr=lines[0].split(); name=hdr[0]; d=int(hdr[1]); Np=int(hdr[2]); nb=int(hdr[3]); bidx=list(map(int,lines[1].split())); cnt=list(map(int,lines[2].split())); pos=3; lam=np.zeros((Np,d),dtype=np.int64); wts=np.zeros(Np,dtype=np.int64); rowpos=0
for k in range(1,d+1):
 for i in range(cnt[k-1]):
  a=list(map(int,lines[pos].split())); pos+=1; assert len(a)==k+1; lam[rowpos,:k]=a[:k]; wts[rowpos]=a[k]; rowpos+=1
assert pos==len(lines) and rowpos==Np
meta=json.loads((E/'bib_n21_meta.json').read_text()); B=np.array(meta['basis'],dtype=np.int64)%7
# inverse of B via rref
A=np.hstack([B%7,np.eye(d,dtype=np.int64)]); inv7=np.array([0,1,4,5,2,3,6]);
for c in range(d):
 nz=np.flatnonzero(A[c:,c]); pr=c+int(nz[0]);
 if pr!=c:A[[c,pr]]=A[[pr,c]]
 A[c]=(A[c]*int(inv7[int(A[c,c])]))%7
 for i in range(d):
  if i!=c and A[i,c]:A[i]=(A[i]-int(A[i,c])*A[c])%7
Binv=A[:,d:]
# check z@Binv == lam set row order and z@B ==?
lam_from_z=(z@Binv)%7; order_ok=np.array_equal(lam_from_z,lam); set_ok={tuple(r) for r in lam_from_z}=={tuple(r) for r in lam}; z_back=(lam@B)%7; zback_ok=np.array_equal(z_back,z)
# ambient Y vs raw D all rows exactly: Y and -Y = D
Ysets={tuple(r) for r in Y}; neg={tuple((-r)%7) for r in Y}; rawset={tuple(r) for r in D}; both={tuple(r) for r in np.vstack([Y,(-Y)%7])}; zero=(0,)*21; matched=((both|{zero})==rawset and len(both)==N-1); wt_amb=((Y!=0).sum(1)); wt_ok=np.array_equal(wt_amb,wtp); wthist_bib={int(k):int(v) for k,v in zip(*np.unique(wts,return_counts=True))}; wthist_raw={int(k):int(v//2) for k,v in zip(*np.unique(wt_raw[wt_raw>0],return_counts=True))}; wthist_ok=wthist_bib==wthist_raw
u=.5549581320873711914221948710064; Ztrue=7.8321922181610704917367472792121015; qpairs=np.array([2*u**int(w)/Ztrue for w in wtp]); qmax=float(np.max(np.abs(q-qpairs))); qbib=np.array([2*u**int(w)/Ztrue for w in wts]); qsortedmax=float(np.max(np.abs(np.sort(qbib)-np.sort(q))))
out={'name':name,'header':{'d':d,'Npairs':Np,'nb_basis':nb},'basis_indices':bidx,'basis_rank':int(np.linalg.matrix_rank(B.astype(float))),'invertible_B':bool(np.array_equal((B@Binv)%7,np.eye(d,dtype=np.int64))),'depth_counts':cnt,'sum_counts':int(sum(cnt)),'all_lam_rows_distinct':len({tuple(r) for r in lam})==Np,'lam_set_matches_zBinv':bool(set_ok),'zset_recovered_lamB':bool({tuple(r) for r in z_back}=={tuple(r) for r in z}),'ambient_plusminus_plus_zero_matches_all_raw_D21':bool(matched),'wt_hist_matches_raw_nonzero_pair_counts':bool(wthist_ok),'ambient_pairs_count':len(Ysets),'raw_D_count':N,'wt_ambient_matches_pairs_wt':bool(wt_ok),'wt_hist_pairs':{str(int(k)):int(v) for k,v in zip(*np.unique(wts,return_counts=True))},'max_abs_q_pairs_vs_highprec_formula':qmax,'max_abs_sorted_q_bib_vs_q_pairs':qsortedmax,'Z_float':float(Ztrue),'q_sum':float(qpairs.sum()),'q_sum_bib':float(qbib.sum()),'expected_qsum':float(1-1/Ztrue),'input_valid':bool(matched and wt_ok and wthist_ok and len({tuple(r) for r in lam})==Np and set_ok and {tuple(r) for r in z_back}=={tuple(r) for r in z} and qmax<1e-16 and qsortedmax<1e-16)}
OUT.joinpath('independent_bnb_input_validation_n21.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=1)); print('sha',hashlib.sha256(OUT.joinpath('independent_bnb_input_validation_n21.json').read_bytes()).hexdigest())
