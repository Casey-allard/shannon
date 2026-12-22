#!/usr/bin/env python3
"""Independent rebuild/audit PodS w2 new n33 F2 n12×n21 candidate single-col best."""
import os,sys,json,time,itertools
import numpy as np
CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
K12=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
# single-column best j=10,c=1,tcode686 -> U row3 col10 = 2 (t=[0,0,0,2]); choose U[3,10]=2
U=np.zeros((4,21),dtype=np.int64); U[3,10]=2
K=np.zeros((11,33),dtype=np.int64); K[:4,:21]=U; K[:4,21:]=K12; K[4:,:21]=K21
rank=A.rank_mod7(K); Kr,piv=A.rref_mod7(K); print('rank',rank,'piv',piv,'rref_self',np.array_equal(np.array(Kr)%7,K%7),'K blocks ok',flush=True)
h12=A.hitting_brute(K12); h21=A.hitting_brute(K21); print('hit12',h12['bad_nonzero'],h12['nonzero_words'],'hit21',h21['bad_nonzero'],h21['nonzero_words'],flush=True)
# Build A12 cosets by full ternary enumeration (531441)
t=time.time(); vals=np.array(list(itertools.product([-1,0,1],repeat=12)),dtype=np.int8); print('ternary',vals.shape,'sec',round(time.time()-t,2),flush=True)
K12m=np.array(K12,dtype=np.int64); syn=(vals.astype(np.int64)@K12m.T)%7; weights=np.array([7**i for i in range(4)],dtype=np.int64); key=syn@weights
def coset_from_vals(target):
 tv=np.array(target,dtype=np.int64)%7; tk=int(tv@weights); X=vals[key==tk]; ok=(X.astype(np.int64)@K12m.T%7==tv).all(); print('A12 target',list(target),'size',len(X),'ok',ok,flush=True); return X
A0=coset_from_vals([0,0,0,0]); Ap=coset_from_vals([0,0,0,2]); Am=coset_from_vals([0,0,0,5])
# D21
D21=A.build_D_mitm(K21); print('D21',D21.shape,flush=True); y10=D21[:,10]; targets=(-(D21.astype(np.int64)@U.T))%7; print('target unique',np.unique(targets,axis=0),'y10 counts',{int(v):int((y10==v).sum()) for v in (-1,0,1)},flush=True)
# build D33 = y concatenated x coset based target code
parts=[]
for i,y in enumerate(D21):
 s=tuple(int(x) for x in targets[i]); X=A0 if s==(0,0,0,0) else (Ap if s==(0,0,0,2) else Am); parts.append(np.concatenate([np.tile(y.astype(np.int8),(len(X),1)),X],axis=1))
D=np.concatenate(parts,axis=0).astype(np.int8); print('D33 shape',D.shape,'unique',len(np.unique(D,axis=0)),'kernel0',bool(((D.astype(np.int64)@K.T)%7==0).all()),'weights sum',int((D!=0).sum()),'sec',round(time.time()-t,2),flush=True)
# verify x block syndrome = -U y for all rows
sy=(D[:,21:].astype(np.int64)@K12m.T)%7; ys=D[:,:21].astype(np.int64); desired=(-(ys@U.T))%7; print('x syndrome equals -Uy all',bool((sy==desired).all()),flush=True)
hist={};
for w in (D!=0).sum(axis=1): hist[int(w)]=hist.get(int(w),0)+1
print('hist',hist,'sum',sum(hist.values()),flush=True); print('digest_lex',A.D_digest_lex(D),flush=True)
t=time.time(); fs=A.trie_float(D); print('FULL_FLOAT',json.dumps({k:float(fs[k]) for k in ('D_size','Z','Ea','target','HminusL','C_full','R_phi','R2','R_J','R_full')}),'sec',round(time.time()-t,2),flush=True)
# compare w2 formula
print('w2 formula single-col 1.5042213188874203 current n33 1.505986090457734 delta',float(fs['R_phi']-1.505986090457734),flush=True)
out={'phase':95,'family':'n33 F2 [[U,K12],[K21,0]]','single_col_best':{'j':10,'c':1,'tcode':686,'U_row3_col10':2},'U':U.tolist(),'K33_rows':K.tolist(),'rank':rank,'pivots':piv,'rref_self':bool(np.array_equal(np.array(Kr)%7,K%7)),'hit12':h12,'hit21':h21,'hit_theorem_nonzero':7**11-1,'hit_note':'if a(top4)!=0 x=aK12 hits by K12 brute2400bad0; if a=0,b(bottom7)!=0 y=bK21 hits by K21 brute823542bad0 -> all nonzero bad0','coset_sizes':{'A0':int(len(A0)),'Aplus2':int(len(Ap)),'Aminus2':int(len(Am))},'D21_y10_counts':{str(int(v)):int((y10==v).sum()) for v in (-1,0,1)},'D_size':int(len(D)),'D_unique':int(len(np.unique(D,axis=0))),'hist':{str(k):v for k,v in sorted(hist.items())},'hist_sum':sum(hist.values()),'D_digest_lex':A.D_digest_lex(D),'kernel_ok':bool(((D.astype(np.int64)@K.T)%7==0).all()),'x_syndrome_ok':bool((sy==desired).all()),'full_float':{k:float(fs[k]) for k in ('D_size','Z','Ea','target','HminusL','C_full','R_phi','R2','R_J','R_full')},'current_n33_ref':1.505986090457734,'delta_float':float(fs['R_phi']-1.505986090457734),'seconds':time.time()-t}
np.save(MY+'/outputs/candidate95_n33_Dnew.npy',D); json.dump(out,open(MY+'/outputs/audit_phase95_candidate_n33_rebuild_clean.json','w'),indent=2); print('DONE')
