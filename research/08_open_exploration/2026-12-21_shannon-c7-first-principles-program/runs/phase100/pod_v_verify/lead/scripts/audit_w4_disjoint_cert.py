#!/usr/bin/env python3
"""Independent lead audit of w4 disjoint spanning-basis certificate (no w4 verifier code reused)."""
import numpy as np,struct,hashlib,json,time
from pathlib import Path
MY=Path(__file__).resolve().parents[2]; W=MY/'c7-v-w4'/'outputs'; t0=time.time()
CR=Path(__file__).resolve().parents[5]
u=0.5549581320873712
spec={'n21':(21,13,'D21.raw','n21_cert.bin'), 'n24new':(24,14,'D24new.raw','n24_cert.bin'), 'n30new':(30,19,'D30new.raw','n30_cert.bin')}
out={'phase':100,'auditor':'lead c7-pod-v independent recomputation from binary cert+raw D','method':'No w4 verification code or PodE DFS reused. Recompute row indices,global disjointness,F7 rank each basis,weights,Z,min pair masses,sum,H bound;compare D raw to authoritative/reference arrays.','B':{}}
for name,(ncols,rdim,rawf,certf) in spec.items():
 raw=np.fromfile(W/rawf,dtype=np.int8).astype(np.int64); assert raw.size%(ncols)==0; D=raw.reshape(-1,ncols); N=len(D); Dm=D%7
 wt=(Dm!=0).sum(axis=1); powu=np.array([u**i for i in range(ncols+1)],float); w=powu[wt]; Z=float(w.sum())
 b=(W/certf).read_bytes(); nb,rd=struct.unpack('<ii',b[:8]); assert rd==rdim
 base=8; idx=np.frombuffer(b,dtype='<i4',count=nb*rd,offset=base).reshape(nb,rd).astype(np.int64); base+=4*nb*rd; mins=np.frombuffer(b,dtype='<f8',count=nb,offset=base).astype(float); assert base+8*nb==len(b)
 flat=idx.ravel(); all_indices=bool(flat.min()>=0 and flat.max()<N); distinct=len(np.unique(flat))==len(flat)
 # per-basis F7 rank on complete ncols coordinates
 def rank7(M):
  M=[list(map(int,r)) for r in M]; nr=len(M); nc=len(M[0]); row=0
  for col in range(nc):
   piv=next((i for i in range(row,nr) if M[i][col]%7),None)
   if piv is None: continue
   M[row],M[piv]=M[piv],M[row]; inv=pow(M[row][col]%7,-1,7); M[row]=[(v*inv)%7 for v in M[row]]
   for i in range(nr):
    if i!=row and M[i][col]%7:
     mul=M[i][col]%7; ri=M[row]; mi=M[i]; M[i]=[(mi[k]-mul*ri[k])%7 for k in range(nc)]
   row+=1
   if row==nr: break
  return row
 bad=[]; ranks=[]; maxmin=0.0
 # vectorize weight pair masses per index
 pair=2*w/Z
 for j in range(nb):
  ids=idx[j]; r=rank7(Dm[ids]); ranks.append(r)
  if r!=rdim or len(set(map(int,ids)))!=rdim: bad.append(int(j))
  mm=float(pair[ids].min()); maxmin=max(maxmin,abs(mm-mins[j]))
 recomputed=np.array([2*w[idx[j]].min()/Z for j in range(nb)],float)
 # faster equivalent? above per basis min exact
 sumcert=float(mins.sum()); sumrec=float(recomputed.sum()); Hbound=1-sumcert
 out['B'][name]={'ncols':ncols,'N':int(N),'D_unique':int(len(np.unique(D,axis=0))),'D_sha256':hashlib.sha256(D.tobytes()).hexdigest(),'weight_hist':{str(int(k)):int(v) for k,v in zip(*np.unique(wt,return_counts=True))},'Z':Z,'nbases':int(nb),'rankdim_cert':int(rd),'all_indices_in_range':all_indices,'all_rows_globally_distinct':distinct,'unique_rows':int(len(np.unique(flat))),'min_basis_rank':int(min(ranks)),'max_basis_rank':int(max(ranks)),'all_bases_rank_rdim':len(bad)==0,'bad_bases':bad[:10],'cert_sha256':hashlib.sha256(b).hexdigest(),'sum_cert':sumcert,'sum_recomputed':sumrec,'max_abs_minpair_diff':float(maxmin),'H_restricted_upper=1-sum':float(Hbound),'m_lower=sum':sumcert}
 print(name,out['B'][name],flush=True)
# compare raw D to reference arrays used/authoritative
for name,(ncols,rdim,rawf,certf) in spec.items():
 D=np.fromfile(W/rawf,dtype=np.int8).astype(np.int16).reshape(-1,ncols)
 ref=None
 if name=='n24new': ref=np.load(W/'_phase100_D24new.npy').astype(np.int16)
 if name=='n30new': ref=np.load(CR/'runs/phase94/pod_v_verify/c7-v-w4/outputs/candidate94_Dnew.npy').astype(np.int16)
 if ref is not None:
  same=ref.shape==D.shape and np.array_equal(ref%7,D%7); out['B'][name]['raw_matches_reference_npy']=bool(same); out['B'][name]['raw_vs_reference_mod7_diff_count']=int(np.sum((ref%7)!=(D%7))); out['B'][name]['raw_unique_values']=[int(x) for x in np.unique(D)]; out['B'][name]['ref_unique_values']=[int(x) for x in np.unique(ref)]; out['B'][name]['reference']='w4 _phase100_D24new.npy' if name=='n24new' else 'phase94 candidate94_Dnew.npy'; assert same
# thresholds/gain simple double arithmetic
mu21=0.05588606702368182; delta21=0.000595336259903821; mu12=0.04854721834118436; delta12=0.003551895249943371
g={}
for B in ['n21','n24new','n30new']:
 m=out['B'][B]['m_lower=sum']; g[B]={'outer_n21':delta21-(delta21+mu21)*m,'outer_n12':delta12-(delta12+mu12)*m}
out['gain_uppers']=g; out['all_gains_negative']=all(v<0 for a in g.values() for v in a.values()); out['seconds']=time.time()-t0
json.dump(out,open(MY/'lead'/'outputs'/'independent_w4_cert_recompute.json','w'),indent=2); print('gains',g,'allneg',out['all_gains_negative'],'sec',round(out['seconds'],2))
