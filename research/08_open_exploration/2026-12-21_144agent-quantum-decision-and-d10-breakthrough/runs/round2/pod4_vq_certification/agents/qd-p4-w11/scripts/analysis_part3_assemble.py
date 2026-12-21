"""Part 3: assemble the corrected-sign, equality-eliminated reduced system,
essential-inequality subset, facial-complement bases, and consolidated ledger.
Sign convention: corrected Pod1 export stores A_psd=-R for all 32 blocks,
so slack b-Ax = svec(B(x)); PSD rows are valid.
"""
import json, hashlib, math, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parents[1]
ROUND2 = HERE.parents[2]
MODEL = ROUND2 / 'pod1_quantum_upper_vq' / 'model'
OUT = HERE / 'outputs'
RED = OUT / 'reduced_system'
RED.mkdir(exist_ok=True)

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1<<20), b''): h.update(b)
    return h.hexdigest()

# load corrected model
Apsd = sp.load_npz(MODEL/'VQ_full_Apsd_rowmajor.npz').tocsr()
Ar   = sp.load_npz(MODEL/'VQ_red4208_Apsd_rowmajor.npz').tocsr()
T    = sp.load_npz(MODEL/'VQ_T_4208_float.npz').tocsc()
Ai   = sp.load_npz(MODEL/'VQ_full_Aineq44.npz').tocsr()
Air  = sp.load_npz(MODEL/'VQ_red4208_Aineq44.npz').tocsr()
bi   = np.load(MODEL/'VQ_full_bineq.npy'); bir = np.load(MODEL/'VQ_red4208_bineq.npy')
qf   = np.load(MODEL/'VQ_full_q.npy'); qr = np.load(MODEL/'VQ_red4208_q.npy')
dims = [int(x) for x in np.load(MODEL/'VQ_psd_dims.npy')]
labels = json.load(open(MODEL/'VQ_psd_labels.json'))['labels']
R = np.load(MODEL/'VQ_blocks_rowmajor.npz')
part1 = json.load(open(OUT/'part1_counts.json'))
part2 = json.load(open(OUT/'facial_reduction.json'))

# --- sign verification on corrected model ---
sign = {}
for k in range(10):
    off = sum(d*(d+1)//2 for d in dims[:22+k]); nxt = off + dims[22+k]*(dims[22+k]+1)//2
    A_sub = Ar[off:nxt].toarray(); R_sub = np.asarray(R[f'R{k}'].astype(float) @ T)
    # corrected: A_red = -R@T (since Apsd=-Rstack)
    sign[f'VQ:{labels[22+k]}'] = {'maxabs_Ared_plus_RT': float(np.max(np.abs(A_sub + R_sub))),
                                    'maxabs_Ared_minus_RT': float(np.max(np.abs(A_sub - R_sub)))}
sign['all_corrected_minus_R'] = all(v['maxabs_Ared_plus_RT'] < 1e-6 for v in sign.values())
sign['convention'] = 'corrected export A=-R: slack b-Ax = svec(B(x)) >=0; base rows match round1 Aord_clean; VQ rows = -(svec(K_V)).'

# our own equality elimination multiply
t0=time.time(); Ar_ours = (Apsd @ T).tocsr()
sign['our_Apsd_T_equals_red_maxabs'] = float(abs(Ar_ours - Ar).max())
sign['ours_nnz'] = int(Ar_ours.nnz)
Air_check = (Ai @ T).tocsr()
sign['our_Aineq_T_equals_red_maxabs'] = float(abs(Air_check - Air).max())
q_check = np.asarray(T.T @ qf).ravel() if not sp.issparse(qf) else None
sign['qred_check_maxabs'] = float(np.max(np.abs(q_check - qr))) if q_check is not None else None

# --- assemble corrected reduced system ---
sp.save_npz(RED/'T_4208.npz', T.tocsc())
sp.save_npz(RED/'Apsd_red_rowmajor_corrected.npz', Ar)   # corrected model A=-R stack; nz 6,811,320
sp.save_npz(RED/'Aineq44_red.npz', Air.tocsr())
np.save(RED/'bineq44_red.npy', bir)
np.save(RED/'q_red4208.npy', qr)
ess = part1['model']['inequality_redundancy']['essential_rows']
sp.save_npz(RED/'Aineq19_essential_red.npz', Air.tocsr()[ess])
np.save(RED/'bineq19_essential_red.npy', bir[ess])
# facial complements Q_k: orthonormal basis of range(kernel_k)^perp = nullspace(kernel_k^T)
fk = np.load(OUT/'facial_kernels.npz')
Qdict = {}
for k in range(32):
    d = dims[k]; kdim = part2['blocks'][k]['kernel_dim']
    if kdim:
        K = fk[f'k{k}']  # d x kdim
        # orthonormal complement via QR of [K, I] or SVD of K^T
        Ufull,_,_ = np.linalg.svd(K.T, full_matrices=True)
        Q = Ufull[kdim:].T  # d x (d-kdim)
        Qdict[f'Q{k}'] = Q
        Qdict[f'K{k}'] = K
np.savez_compressed(OUT/'facial_complements_Q.npz', **Qdict)
# block metadata with row offsets & facial row counts
offs=[0]
for d in dims: offs.append(offs[-1]+d*(d+1)//2)
block_meta=[]
for k in range(32):
    d=dims[k]; kd=part2['blocks'][k]['kernel_dim']
    lab=labels[k]
    isc = not lab.startswith('old:M2')
    ncomp = d//2 if isc else None
    block_meta.append({
      'index':k,'label':lab,'realified_dim':int(d),'row_start':int(offs[k]),'row_end':int(offs[k+1]),
      'realified_svec_rows':int(offs[k+1]-offs[k]),
      'kernel_dim_real':int(kd),'facial_dim_after':int(d-kd),
      'facial_rows_after':int((d-kd)*(d-kd+1)//2),
      'native_kind':'complex_Hermitian' if isc else 'real_symmetric',
      'native_complex_dim':int(ncomp) if isc else None,
      'native_rows_before':int(ncomp*ncomp) if isc else int(d*(d+1)//2),
      'native_rows_after_facial':int((ncomp-kd//2)**2) if isc else int((d-kd)*(d-kd+1)//2),
      'zero_rows_red4208':int(part1['model']['zero_rows_vq_red_per_block'][k-22] if k>=22 else part1['model']['zero_rows_base_red_per_block'][k]),
    })
(RED/'block_metadata.json').write_text(json.dumps({
  'convention':'row-major upper-triangle sqrt2 realified svec; corrected A=-R rows',
  'blocks':block_meta,
  'facial_transform':'For block k: K_k (d x k) from facial_kernels.npz; Q_k (d x (d-k)) in facial_complements_Q.npz; reduced block matrix is Q_k^T B(x) Q_k, svec rows (d-k)(d-k+1)/2.',
}, indent=1))

# --- hashes of model inputs ---
hashes={}
for f in ['VQ_full_Apsd_rowmajor.npz','VQ_red4208_Apsd_rowmajor.npz','VQ_T_4208_float.npz',
          'VQ_full_Aeq749.npz','VQ_full_Aeq793_all.npz','VQ_full_Aineq44.npz','VQ_red4208_Aineq44.npz',
          'VQ_psd_dims.npy','VQ_psd_labels.json','VQ_blocks_rowmajor.npz']:
    hashes[f]=sha(MODEL/f)

# --- consolidated ledger ---
ledger = {
 'agent':'qd-p4-w11','round':2,'task':'task-44',
 'assignment':'symmetry/facial/redundant-constraint reduction analysis of the V_Q-strengthened degree-4 SDP',
 'model_inputs_sha256': hashes,
 'corrected_sign_verification': sign,
 'raw_model': {
   'variables':4957,'blocks':32,'base_blocks':22,'vq_blocks':10,
   'realified_psd_dim_total':1219,'realified_psd_svec_rows':33048,
   'psd_rows_base':19496,'psd_rows_vq':13552,
   'equality_rows_augmented':793,'inequality_rows':44,
 },
 'symmetry_orbit_counts': part1['group_counts'],
 'reduction_counts': {
   'equalites': part1['model']['equality_redundancy'],
   'inequalities': part1['model']['inequality_redundancy'] | {'essential_rows_list': ess},
   'variable_elimination': {
      'raw_vars':4957,'free_vars_after_T':4208,'eliminated':749,
      'T_nnz':int(T.nnz),'nullspace_residual_maxabs_Aeq793_T':part1['model']['maxabs_Aeq793_T'],
      'raw_zero_columns_of_ApsdAeqAineq':0,
      'forced_zero_columns_from_round1_zero_product_identities':552,
      'note':'VQ blocks have nonzero coefficients on the 552 raw zero-product columns, so equality elimination T is essential before PSD rows; after T no zero columns.',},
   'psd_zero_rows': {
      'full_4957_coords':int(part1['model']['zero_rows_psd_full']),
      'free_4208_coords':int(part1['model']['zero_rows_psd_red4208']),
      'full_fraction':float(part1['model']['zero_rows_psd_full']/33048),
      'free_fraction':float(part1['model']['zero_rows_psd_red4208']/33048),
      'base_red_per_block':part1['model']['zero_rows_base_red_per_block'],
      'vq_red_per_block':part1['model']['zero_rows_vq_red_per_block'],
      'note':'zero svec rows are constant-zero matrix entries; omit from A with fixed zero coordinate, PSD matrix dimension unchanged.'},
   'facial_common_kernel': part2['totals'],
   'K_VQ_combined_kernels': part2['K_VQ_combined'],
   'native_complex_hermitian': {
      'rows_realified_before':33048,'rows_native_complex_before':17494,'saving_rows_before':15554,
      'rows_realified_after_facial':30517,'rows_native_complex_after_facial':16219,'saving_rows_after_facial':14298,
      'complex_cone_sizes_old':[21,10,6,3,12,6,12,6,24,12],
      'complex_cone_sizes_K_and_VQ':[42,20,12,6,24,12,24,12,48,24],
      'real_M2_blocks_unchanged':[50,49],
      'note':'Replacing realified 2n x 2n PSD cones by native n x n complex Hermitian PSD cones is an exact reformulation (same feasible set), reducing cone real dimension from n(2n+1) to n^2.'},
   'block_diagonalization': {
      'symmetry_group':'S11 x Aut(C7^2) = S11 x (D7 wr S2), order 15,647,385,600; stabilizer H0=S10 x D4(Q0), order 29,030,400',
      'status':'already fully reduced to S11 triv/std x D4 irreps (A1,A2,B1,B2,E): 12 old blocks (10 complex + 2 real M2) + 10 K blocks + 10 VQ blocks = 32 blocks. No further group block reduction remains.',
      'aut_orbits':{'vertices':1,'unordered_pairs_incl_diag':10,'edges':2,'ordered_pairs':10,'4cliques':1,'D4_Q0_ordered_pair_orbits':325,'H0_site_pair_index':1625},
      'E_T_orbits':{'E':1463,'T':3082},'X_orbits':20,'old_orbits':392,
   },
 },
 'assembled_reduced_system': {
   'directory':'outputs/reduced_system/',
   'files':['T_4208.npz','Apsd_red_rowmajor_corrected.npz','Aineq44_red.npz','bineq44_red.npy','q_red4208.npy',
            'Aineq19_essential_red.npz','bineq19_essential_red.npy','block_metadata.json'],
   'facial_files':['outputs/facial_reduction.json','outputs/facial_kernels.npz','outputs/facial_complements_Q.npz'],
   'dimensions':{'variables':4208,'psd_blocks':32,'psd_rows_rowmajor':33048,
                 'psd_rows_after_facial_realified':30517,'native_complex_hermitian_rows':17494,
                 'native_complex_hermitian_rows_after_facial':16219,
                 'ineq_rows':44,'ineq_essential_rows':19,'equalities':0},
   'note':'Sign corrected: all VQ rows are stored as A=-R. Aineq19 contains the 19 essential nonnegative rows; Aineq44 retains the full semantic ledger. Facial bases are numerical (double precision, residual <=1.4e-8 for A1_triv kernel; exact structure otherwise); exact algebraic facial proof not claimed.',
 },
 'timing_s': round(time.time()-t0,1),
}
(OUT/'reduction_analysis.json').write_text(json.dumps(ledger, indent=1))
print(json.dumps({'sign':sign,'essential_rows':ess,'outputs':str(OUT/'reduction_analysis.json')}, indent=1))
