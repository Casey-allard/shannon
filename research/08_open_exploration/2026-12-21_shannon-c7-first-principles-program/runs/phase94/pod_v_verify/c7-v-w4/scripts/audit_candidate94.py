#!/usr/bin/env python3
"""Independent rebuild/audit of PodE w1 new n30 candidate (B-first rows)."""
import os,sys,json,time,itertools
import numpy as np
CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
cand=json.load(open(CR+'/runs/94/pod_e_entropy/members/c7-e-w1/outputs/03_candidate_new_best.json')) if False else json.load(open(CR+'/runs/phase94/pod_e_entropy/members/c7-e-w1/outputs/03_candidate_new_best.json'))
K=np.array(cand['candidate_rows'],dtype=np.int64); print('loaded K',K.shape,flush=True)
K21=K[:7,9:]; K9=K[7:,:9]; U=K[:7,:9]
print('top-right==K21?',K[:7,9:].shape,'bottom-left K9',K[7:,:9].shape,'bottom-right zero',not K[7:,9:].any(),'top-left nonzero cols',[int(i) for i in np.where(U.any(axis=0))[0]],'Ucol5',U[:,5].tolist(),flush=True)
rank=A.rank_mod7(K); Kr,piv=A.rref_mod7(K); Kr=np.array(Kr,dtype=np.int64); print('rank',rank,'piv',piv,'piv reported',cand['pivots'],'rref_self',np.array_equal(Kr%7,K%7),flush=True)
# factor hitting brutes
h21=A.hitting_brute(K21); h9=A.hitting_brute(K9); print('hit21',h21,'hit9',h9,flush=True)
# D9
D9=A.build_D_mitm(K9); print('D9',D9.shape,'weights sum',int((D9!=0).sum()),flush=True)
# coset builder MITM independently split10/11
K21m=K21.astype(np.int64); weights=np.array([7**i for i in range(7)],dtype=np.int64)
def ternary_mat(d):
 arr=np.array(list(itertools.product([-1,0,1],repeat=d)),dtype=np.int8); return arr
t=time.time(); L=ternary_mat(10); R=ternary_mat(11); print('MITM arrays',L.shape,R.shape,'sec',round(time.time()-t,2),flush=True)
SL=(L.astype(np.int64)@K21m[:,:10].T)%7; SR=(R.astype(np.int64)@K21m[:,10:].T)%7
keyL=SL@weights; keyR=SR@weights
from collections import defaultdict
left_by=defaultdict(list)
for i,k in enumerate(keyL.tolist()): left_by[k].append(i)
# group right by key with representative SR vector
right_by=defaultdict(list); right_vec={}
for i,k in enumerate(keyR.tolist()):
 right_by[k].append(i); right_vec[k]=SR[i]
def coset(target):
 target=np.asarray(target,dtype=np.int64)%7; out=[]
 # needed left syndrome = target - SR coordinatewise mod7; encode key from needed vector
 for kr,ri in right_by.items():
  req=(target-right_vec[kr])%7; kl=int(req@weights)
  li=left_by.get(kl)
  if not li: continue
  la=L[np.array(li,dtype=np.int64)]; ra=R[np.array(ri,dtype=np.int64)]
  LA=np.repeat(la,len(ra),axis=0); RA=np.tile(ra,(len(la),1)); out.append(np.concatenate([LA,RA],axis=1))
 X=np.concatenate(out,axis=0) if out else np.zeros((0,21),dtype=np.int8)
 ok=(X.astype(np.int64)@K21m.T%7==target).all(); print('coset target',target.tolist(),'size',len(X),'syndrome ok',ok,flush=True); return X
A0=coset([0]*7); Ap=coset([0,0,3,0,0,6,0]); Am=coset([0,0,4,0,0,1,0])
D21=A.build_D_mitm(K21)
def setcodes(X): return set((X.astype(np.int64)+1)@np.array([3**i for i in range(21)],dtype=np.int64))
print('A0 equals audited D21',setcodes(A0)==setcodes(D21),'minus equals -plus',setcodes(Am)==setcodes(-Ap.astype(np.int64)),flush=True)
# build Dnew natural order y then x
parts=[]; targets=[]
for y in D9:
 y5=int(y[5]); X={0:A0,1:Ap,-1:Am}[y5]; parts.append(np.concatenate([np.tile(y,(len(X),1)),X],axis=1)); targets.extend([y5]*len(X))
D=np.concatenate(parts,axis=0).astype(np.int8); targets=np.array(targets,dtype=np.int8)
print('Dnew shape',D.shape,'unique',len(np.unique(D,axis=0)),'kernel K@D=0',bool(((D.astype(np.int64)@K.T)%7==0).all()),'weights sum',int((D!=0).sum()),'sec',round(time.time()-t,2),flush=True)
# verify block condition x syndrome=y5*t*
xlast=D[:,9:].astype(np.int64); yfirst=D[:,:9].astype(np.int64); sy=(xlast@K21.T)%7; desired=(yfirst[:,5:6]*np.array([[0,0,3,0,0,6,0]],dtype=np.int64))%7
print('x syndrome equals y5*t* for all',bool((sy==desired).all()),flush=True)
# digest / hist
weights_D=(D!=0).sum(axis=1); hist={};
for w in weights_D: hist[int(w)]=hist.get(int(w),0)+1
print('hist',hist,'sum',sum(hist.values()),flush=True)
print('digest_lex',A.D_digest_lex(D),flush=True)
t=time.time(); fs=A.trie_float(D); print('FULL_FLOAT',json.dumps({k:float(fs[k]) for k in ('D_size','Z','Ea','target','HminusL','C_full','R_phi','R2','R_J','R_full')}),'sec',round(time.time()-t,2),flush=True)
out={'phase':94,'candidate_source':'PodE w1 03_candidate_new_best.json','candidate_rows':K.tolist(),'column_order':'B-first y0..8,x0..20','rank':rank,'pivots':piv,'reported_pivots':cand['pivots'],'rref_self':bool(np.array_equal(Kr%7,K%7)),'rank_matches':rank==cand['rank'],'pivots_match':piv==cand['pivots'],'hit21':h21,'hit9':h9,'hit_theorem_nonzero':282475248,'hit_note':'if top coefficients a!=0, x=aK21 hits by K21 bad0 brute; if a=0,b!=0 y=bK9 hits by K9 bad0 brute -> all nonzero bad0','D_size':int(len(D)),'D_unique':int(len(np.unique(D,axis=0))),'D_weight_hist':{str(k):v for k,v in sorted(hist.items())},'D_digest_lex':A.D_digest_lex(D),'kernel_ok':bool(((D.astype(np.int64)@K.T)%7==0).all()),'x_syndrome_equals_y5_tstar':bool((sy==desired).all()),'coset_sizes':{'A0':int(len(A0)),'Aplus':int(len(Ap)),'Aminus':int(len(Am))},'D9_size':int(len(D9)),'y5_counts':{str(int(x)):int((D9[:,5]==x).sum()) for x in (-1,0,1)},'full_float':{k:float(fs[k]) for k in ('D_size','Z','Ea','target','HminusL','C_full','R_phi','R2','R_J','R_full')},'w1_full_float':cand['full_float'],'seconds':time.time()-t}
np.save(MY+'/outputs/candidate94_Dnew.npy',D)
json.dump(out,open(MY+'/outputs/audit_phase94_candidate_n30_rebuild_clean.json','w'),indent=2)
print('DONE')
