#!/usr/bin/env python3
"""Lead qd-pod4 R2-4: independent linear-algebra/hash audit of Pod1 VQ export (read-only on Pod1)."""
import hashlib, json, os
import numpy as np
import scipy.sparse as sp
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough'
M=os.path.join(ROOT,'runs/round2/pod1_quantum_upper_vq/model')
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as fh:
        for c in iter(lambda: fh.read(1<<20), b''): h.update(c)
    return h.hexdigest()
def load_sp(fn):
    z=np.load(os.path.join(M,fn))
    shape=tuple(int(x) for x in z['shape'])
    cls=sp.csr_matrix if len(z['indptr'])==shape[0]+1 else sp.csc_matrix
    return cls((z['data'],z['indices'],z['indptr']),shape=shape)
def dense_rows(A, idx):
    # A csc: subset rows via csr conversion
    C=A.tocsr()
    return C[idx].toarray()
out={}
# 1 hashes
with open(os.path.join(M,'VQ_MODEL_SHA256.json')) as fh: sha_man=json.load(fh)
bad=[]; checked=0
for fn,rec in sha_man['files'].items():
    p=os.path.join(M,fn); checked+=1
    if not os.path.exists(p) or sha(p)!=rec['sha256'] or os.path.getsize(p)!=rec['bytes']:
        bad.append((fn, os.path.exists(p), os.path.getsize(p) if os.path.exists(p) else None))
out['hash_check']={'files_checked':checked,'mismatches':bad}
# 2 dims/rows
with open(os.path.join(M,'VQ_psd_labels.json')) as fh: labels=json.load(fh)
dims=labels['dims']; rows=[d*(d+1)//2 for d in dims]
out['dims']={'n_blocks':len(dims),'sum_rows':sum(rows),'labels_count':len(labels['labels']),'dims_match_manifest':dims==sha_man['psd_dims']}
out['block_row_offsets']=[int(x) for x in np.cumsum([0]+rows)]
# 3 load sparse
Ar=load_sp('VQ_full_Apsd_rowmajor.npz'); Ac=load_sp('VQ_full_Apsd_colmajor.npz')
Ae=load_sp('VQ_full_Aeq749.npz'); Aeall=load_sp('VQ_full_Aeq793_all.npz'); Ai=load_sp('VQ_full_Aineq44.npz')
T=load_sp('VQ_T_4208_float.npz')
Rr=load_sp('VQ_red4208_Apsd_rowmajor.npz'); Rc=load_sp('VQ_red4208_Apsd_colmajor.npz'); Ri=load_sp('VQ_red4208_Aineq44.npz')
perm=np.load(os.path.join(M,'VQ_svec_col_row_perm.npy'))
bpsd=np.load(os.path.join(M,'VQ_full_bpsd.npy')); bineq=np.load(os.path.join(M,'VQ_full_bineq.npy')); q=np.load(os.path.join(M,'VQ_full_q.npy'))
rbpsd=np.load(os.path.join(M,'VQ_red4208_bpsd.npy')); rbineq=np.load(os.path.join(M,'VQ_red4208_bineq.npy')); rq=np.load(os.path.join(M,'VQ_red4208_q.npy'))
out['shapes']={'Ar':Ar.shape,'Ac':Ac.shape,'Ae':Ae.shape,'Aeall':Aeall.shape,'Ai':Ai.shape,'T':T.shape,'Rr':Rr.shape,'Rc':Rc.shape,'Ri':Ri.shape,'perm':perm.shape}
out['nnz']={'Ar':int(Ar.nnz),'Ac':int(Ac.nnz),'Ae':int(Ae.nnz),'Aeall':int(Aeall.nnz),'Ai':int(Ai.nnz),'T':int(T.nnz),'Rr':int(Rr.nnz),'Rc':int(Rc.nnz),'Ri':int(Ri.nnz)}
# 4 colmajor permutation
out['colmajor_equals_row_perm']=bool(np.array_equal(Ac.toarray(), Ar.toarray()[perm])) if Ar.shape[0]*Ar.shape[1] < 5e7 else None
# sparse row-permutation check: permute rows of Ar
Pr=sp.csr_matrix((np.ones(len(perm)),(np.arange(len(perm)),perm)),shape=(len(perm),len(perm)))
# Ac == P Ar  (row k of Ac = row perm[k] of Ar)
_d=(Ac.tocsr()-Pr@Ar.tocsr()).tocsr()
out['colmajor_rowperm_exact']=bool(_d.nnz==0)
_d2=(Rc.tocsr()-Pr@Rr.tocsr()).tocsr()
out['reduced_colmajor_rowperm_exact']=bool(_d2.nnz==0)
# 5 b vectors
out['b_psd']={'shape':list(bpsd.shape),'nonzero':np.flatnonzero(bpsd).tolist(),'values':bpsd[np.flatnonzero(bpsd)].tolist()}
out['b_ineq']={'shape':list(bineq.shape),'nonzero':np.flatnonzero(bineq).tolist(),'values':bineq[np.flatnonzero(bineq)].tolist()}
out['q']={'shape':list(q.shape),'nonzero':np.flatnonzero(q).tolist(),'values':q[np.flatnonzero(q)].tolist()}
out['red_b_identical']=bool(np.array_equal(bpsd,rbpsd) and np.array_equal(bineq,rbineq))
# 6 T elimination
resid=(Aeall@T)
resid=resid.tocsr()
out['T']={'shape':list(T.shape),'max_abs_Aeall_T':float(np.max(np.abs(resid.data))) if resid.nnz else 0.0,
          'nnz_Aeall_T':int(resid.nnz),'rank_T_numeric':'skipped_slow_dense_svd'}
out['qred_equals_TTq']=bool(np.allclose(rq, T.T@q, atol=1e-12))
# reduced A vs full@T
D1=(Rr-Ar@T).tocsr()
out['red_Apsd_rowmajor_matches_fullT']=bool(D1.nnz==0 or np.max(np.abs(D1.data))<1e-9)
D1c=(Rc-Ac@T).tocsr()
out['red_Apsd_colmajor_matches_fullT']=bool(D1c.nnz==0 or np.max(np.abs(D1c.data))<1e-9)
D2=(Ri-Ai@T).tocsr()
out['red_Aineq_matches_fullT']=bool(D2.nnz==0 or np.max(np.abs(D2.data))<1e-9)
# 7 ranks
Aed=Ae.toarray()
out['rank_Aeq749_numeric']=int(np.linalg.matrix_rank(Aed))
out['rank_Aeq793_numeric']=int(np.linalg.matrix_rank(Aeall.toarray()))
out['rank_Aineq44_numeric']=int(np.linalg.matrix_rank(Ai.toarray()))
# 8 block checks: old/vq nnz & VQ last-10 match R0..R9
old_rows=sum(rows[:22]); vq_rows=sum(rows[22:])
out['rows']={'old_rows':old_rows,'vq_rows':vq_rows,'total':old_rows+vq_rows,'old_rows_expected':19496,'vq_rows_expected':13552}
out['nnz_split']={'old_rows_nnz':int(Ar[:old_rows].nnz),'vq_rows_nnz':int(Ar[old_rows:].nnz),'expected_old':268671,'expected_vq':3194867}
z=np.load(os.path.join(M,'VQ_blocks_rowmajor.npz'))
Rstack=np.vstack([z[f'R{k}'] for k in range(10)])
# compare nonzero counts and random rows
vqA=Ar[old_rows:].tocsr()
sidx=list(range(0,13552,137))
dense_exp=np.vstack([vqA[i].toarray().ravel() for i in sidx])
out['vq_blocks_sample_rows_equal_plusR']=bool(np.allclose(Rstack[sidx], dense_exp, atol=0, rtol=0))
out['vq_blocks_sample_rows_equal_minusR']=bool(np.allclose(-Rstack[sidx], dense_exp, atol=0, rtol=0))
out['export_sign_is_minusR']=bool(np.allclose(-Rstack[sidx], dense_exp, atol=0, rtol=0))
out['note_post_refix']='After Pod1 re-export (11:23 UTC) VQ rows equal -Rstack; pre-fix (11:11 UTC) export had +Rstack (erratum).'
# Compare all rows in chunks via csr dense only for sparse pattern count
diff_nnz=abs(int(vqA.nnz)-int(np.count_nonzero(Rstack)))
out['vq_blocks_total_nnz']={'export_nnz':int(vqA.nnz),'Rstack_nnz':int(np.count_nonzero(Rstack)),'diff':diff_nnz}
# compare random row values
idx=[0,17,900,3999,9000,13551]
dense_export=np.vstack([vqA[i].toarray().ravel() for i in idx])
out['vq_blocks_sample_rows_equal']=bool(np.allclose(Rstack[idx], dense_export, atol=0))
# 9 Aineq row1 structure
rows_i,cols_i=Ai.nonzero(); vals_i=Ai.data
r1=[(int(c),float(v)) for r,c,v in zip(rows_i,cols_i,vals_i) if r==1]
out['Aineq_row1']={'entries':r1[:20],'n':len(r1)}
# 10 old rows of Ar vs VQ_blocks export? extra: verify Ar row counts per block non-zero
out['block_nnz_first_old']=int(Ar[:old_rows].nnz)
with open('lead_model_linalg_audit.json','w') as fh: json.dump(out,fh,indent=2,default=lambda o: int(o) if isinstance(o,np.integer) else float(o) if isinstance(o,np.floating) else str(o))
print(json.dumps({k:v for k,v in out.items() if k not in ('block_row_offsets',)},indent=1)[:6000])
