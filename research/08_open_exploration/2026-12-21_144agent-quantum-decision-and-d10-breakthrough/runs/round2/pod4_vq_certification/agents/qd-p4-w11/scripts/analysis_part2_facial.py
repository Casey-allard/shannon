"""Part 2: exact-block facial (common-kernel) reduction in the 4208-dim free space,
for all 32 blocks and matched K+VQ pairs; native complex Hermitian cone row counts.
Saves outputs/facial_reduction.json and outputs/facial_kernels.npz.
Numerical eigen-decomposition on exact-coefficient-derived sparse maps (double precision);
kernels are reported with relative tolerance and residual checks.
"""
import json, math, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parents[1]
ROUND2 = HERE.parents[2]
MODEL = ROUND2 / 'pod1_quantum_upper_vq' / 'model'
OUT = HERE / 'outputs'
Ar = sp.load_npz(MODEL/'VQ_red4208_Apsd_rowmajor.npz').tocsr()
dims = [int(x) for x in np.load(MODEL/'VQ_psd_dims.npy')]
labels = json.load(open(MODEL/'VQ_psd_labels.json'))['labels']
offs = [0]
for d in dims: offs.append(offs[-1]+d*(d+1)//2)
assert offs[-1] == Ar.shape[0]

def unpack_U(d):
    m = d*(d+1)//2
    rows=[]; cols=[]; data=[]
    r=0
    for i in range(d):
        for j in range(i,d):
            sc = 1.0 if i==j else 1.0/math.sqrt(2.0)
            rows.append(r); cols.append(i*d+j); data.append(sc)
            if i!=j:
                rows.append(r); cols.append(j*d+i); data.append(sc)
            r+=1
    return sp.csr_matrix((data,(rows,cols)), shape=(m,d*d))

def G_of_block(blk, d, U=None):
    m = d*(d+1)//2
    assert blk.shape[0]==m, (blk.shape, m)
    if U is None: U = unpack_U(d)
    G = np.zeros((d,d)); nf = blk.shape[1]; chunk = 512
    for s in range(0, nf, chunk):
        ci = np.arange(s, min(s+chunk, nf))
        Rc = blk[:, ci].toarray()
        V = (U.T @ Rc).T
        V3 = V.reshape(-1, d, d)
        G += np.einsum('cab,cbe->ae', V3, V3, optimize=True)
    return 0.5*(G+G.T)

t0=time.time()
res_blocks = []
G_cache = {}
kern_cache = {}
for k in range(32):
    d = dims[k]; blk = Ar[offs[k]:offs[k+1]]
    U = unpack_U(d)
    G = G_of_block(blk, d, U)
    ev, V = np.linalg.eigh(G)
    maxev = float(ev[-1]) if len(ev) else 0.0
    # relative tolerance: eigenvalues < 1e-9 * maxeig (and < 1e-7 absolute)
    tol = max(1e-9*maxev, 1e-8)
    kdim = int(np.sum(ev < tol))
    # residual of kernel basis in G
    kb = V[:, :kdim]
    residual = float(np.max(np.abs(G @ kb))) if kdim else 0.0
    res_blocks.append(dict(index=k, label=labels[k], real_dim=int(d),
                           rows=int(blk.shape[0]), kernel_dim=kdim,
                           eig_min=float(ev[0]), eig_max=maxev,
                           tol=tol, kernel_residual=residual,
                           next_eig=float(ev[kdim]) if kdim < d else None))
    G_cache[k] = G; kern_cache[k] = kb
    print(k, labels[k], 'd',d,'rows',blk.shape[0],'kernel',kdim,'eigmin',float(ev[0]),'max',maxev,'res',residual,'t',round(time.time()-t0,1), flush=True)

# combined K+VQ matched sector pairs
comb = []
for j in range(10):
    kk = 12 + j   # clique_K blocks are indices 12..21
    vv = 22 + j
    assert labels[kk].split(':')[1].strip() == labels[vv].split(':')[1].strip(), (labels[kk], labels[vv])
    G = G_cache[kk] + G_cache[vv]
    ev = np.linalg.eigvalsh(G)
    maxev = float(ev[-1]); tol = max(1e-9*maxev, 1e-8)
    kd = int(np.sum(ev < tol))
    comb.append(dict(sector=labels[vv].split(':')[1], K_index=kk, VQ_index=vv,
                     real_dim=dims[kk], K_kernel=int(res_blocks[kk]['kernel_dim']),
                     VQ_kernel=int(res_blocks[vv]['kernel_dim']),
                     combined_kernel=kd, eig_min=float(ev[0]), eig_max=maxev))
    print('combined',comb[-1], flush=True)

# native complex Hermitian cone row counts & facial reduction totals
def is_complex_block(k):
    lab = labels[k]
    if lab.startswith('old:M2'): return False
    return True
native_rows_before = 0; native_rows_after_facial = 0
real_rows_before = 0; real_rows_after_facial = 0
dim_before = 0; dim_after = 0
for k in range(32):
    d = dims[k]; kdim = res_blocks[k]['kernel_dim']; r = res_blocks[k]['real_dim']
    real_rows_before += d*(d+1)//2
    real_rows_after_facial += (d-kdim)*(d-kdim+1)//2
    dim_before += d; dim_after += d-kdim
    if is_complex_block(k):
        n = d//2  # complex dimension; realified dim = 2n
        assert kdim % 2 == 0, (k, labels[k], kdim)
        kr = kdim//2
        native_rows_before += n*n
        native_rows_after_facial += (n-kr)*(n-kr)
    else:
        # real symmetric block: native real svec = d(d+1)/2
        native_rows_before += d*(d+1)//2
        native_rows_after_facial += (d-kdim)*(d-kdim+1)//2

base = list(range(22)); vq = list(range(22,32))
summary = {
 'tolerance_rule': 'tol=max(1e-9*maxeig,1e-8) on G=sum_j A_j^2 (PSD); kernel residual reported',
 'blocks': res_blocks,
 'K_VQ_combined': comb,
 'totals': {
   'blocks': 32,
   'realified_dim_before': int(dim_before), 'realified_dim_after_facial': int(dim_after),
   'realified_rows_before': int(real_rows_before), 'realified_rows_after_facial': int(real_rows_after_facial),
   'base_realified_dim_before': int(sum(dims[k] for k in base)),
   'base_realified_dim_after_facial': int(sum(dims[k]-res_blocks[k]['kernel_dim'] for k in base)),
   'base_realified_rows_before': int(sum(dims[k]*(dims[k]+1)//2 for k in base)),
   'base_realified_rows_after_facial': int(sum((dims[k]-res_blocks[k]['kernel_dim'])*(dims[k]-res_blocks[k]['kernel_dim']+1)//2 for k in base)),
   'vq_realified_dim_before': int(sum(dims[k] for k in vq)),
   'vq_realified_dim_after_facial': int(sum(dims[k]-res_blocks[k]['kernel_dim'] for k in vq)),
   'vq_realified_rows_before': int(sum(dims[k]*(dims[k]+1)//2 for k in vq)),
   'vq_realified_rows_after_facial': int(sum((dims[k]-res_blocks[k]['kernel_dim'])*(dims[k]-res_blocks[k]['kernel_dim']+1)//2 for k in vq)),
   'base_kernel_dims_sum': int(sum(res_blocks[k]['kernel_dim'] for k in base)),
   'vq_kernel_dims_sum': int(sum(res_blocks[k]['kernel_dim'] for k in vq)),
   'total_kernel_dims_sum': int(sum(res_blocks[k]['kernel_dim'] for k in range(32))),
   'native_complex_hermitian_rows_before': int(native_rows_before),
   'native_complex_hermitian_rows_after_facial': int(native_rows_after_facial),
   'realified_rows_saving_vs_native_before': int(real_rows_before-native_rows_before),
   'realified_rows_saving_vs_native_after_facial': int(real_rows_after_facial-native_rows_after_facial),
   'native_complex_hermitian_rows_after_facial_plus_realM2': int(native_rows_after_facial),
 },
 'timing_s': round(time.time()-t0,1),
}
(OUT/'facial_reduction.json').write_text(json.dumps(summary, indent=1))
np.savez_compressed(OUT/'facial_kernels.npz', **{f'k{k}': kern_cache[k] for k in range(32) if kern_cache[k].size},
                    **{f'G{k}': G_cache[k] for k in range(32)})
print('TOTALS', json.dumps(summary['totals'], indent=1))
print('time', summary['timing_s'])
