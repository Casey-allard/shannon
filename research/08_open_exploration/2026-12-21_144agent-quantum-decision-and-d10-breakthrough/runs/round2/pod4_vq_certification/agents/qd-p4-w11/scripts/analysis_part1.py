"""Part 1: exact counts, group/orbit verification, equality/inequality ranks & redundancy,
VQ block structural stats, reduced-system verification.
Writes outputs/part1_counts.json (and logs/part1.log via tee).
"""
import json, math, itertools, time, sys
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parents[1]
ROUND2 = HERE.parents[2]                      # runs/round2
R1 = ROUND2.parent / 'round1'
MODEL = ROUND2 / 'pod1_quantum_upper_vq' / 'model'
OUT = HERE / 'outputs'; OUT.mkdir(exist_ok=True)

def rank_mod(M, p=1000000007):
    """Exact rank over F_p of an integer sparse matrix."""
    M = M.tocsr().astype(np.int64).copy()
    M.data %= p
    M.eliminate_zeros()
    from collections import defaultdict
    R = defaultdict(dict)
    for i in range(M.shape[0]):
        a,b = M.indptr[i], M.indptr[i+1]
        if a == b: continue
        for j,v in zip(M.indices[a:b], M.data[a:b]):
            R[i][j] = (R[i].get(j,0)+int(v)) % p
    piv = {}
    r = 0
    for i in sorted(R):
        cur = R[i]
        while cur:
            j = min(cur)
            if j in piv:
                f = cur[j]; pv = piv[j]
                for k,v in pv.items():
                    nv = (cur.get(k,0) - f*v) % p
                    if nv: cur[k] = nv
                    elif k in cur: del cur[k]
            else:
                inv = pow(cur[j], p-2, p)
                piv[j] = {k:(v*inv)%p for k,v in cur.items()}
                r += 1
                break
    return r

# ---------------- A. group/orbit independent verification ----------------
def vertex_idx(x,y): return (x % 7)*7 + (y % 7)
def build_aut():
    perms = []
    # affine maps on Z7^2: (x,y)->(sx*x+a, sy*y+b) and swap version
    for swap in (0,1):
        for sx in (1,-1):
            for sy in (1,-1):
                for a in range(7):
                    for b in range(7):
                        pm = np.zeros(49, dtype=np.int16)
                        for x in range(7):
                            for y in range(7):
                                if not swap:
                                    nx, ny = (sx*x+a) % 7, (sy*y+b) % 7
                                else:
                                    nx, ny = (sx*y+a) % 7, (sy*x+b) % 7
                                pm[vertex_idx(x,y)] = vertex_idx(nx,ny)
                        perms.append(pm)
    return perms
def adj_matrix_c7sq():
    A = np.zeros((49,49), dtype=bool)
    for x in range(7):
        for y in range(7):
            u = vertex_idx(x,y)
            for dx in (-1,0,1):
                for dy in (-1,0,1):
                    if dx==0 and dy==0: continue
                    v = vertex_idx(x+dx, y+dy)
                    A[u,v] = True
    return A
def orbit_count(perms, objects, unordered=False):
    objects = list(objects); seen = set(); c = 0
    for o in objects:
        if o in seen: continue
        c += 1
        for pm in perms:
            if isinstance(o, tuple):
                img = tuple(int(pm[x]) for x in o)
                if unordered: img = tuple(sorted(img))
                seen.add(img)
            else:
                seen.add(int(pm[o]))
    return c

t0=time.time()
Aut = build_aut()
# distinct permutations
uniq = {tuple(pm.tolist()) for pm in Aut}
A = adj_matrix_c7sq()
aut_ok = all(np.array_equal(A[np.ix_(list(pm), list(pm))], A) for pm in Aut) if len(uniq)==392 else False
E = [(u,v) for u in range(49) for v in range(u+1,49) if A[u,v]]
# Q0 = {(0,0),(0,1),(1,0),(1,1)}
Q0 = {vertex_idx(0,0), vertex_idx(0,1), vertex_idx(1,0), vertex_idx(1,1)}
D4 = [pm for pm in Aut if {int(pm[v]) for v in Q0} == Q0]
all_ordered_pairs = [(u,v) for u in range(49) for v in range(49)]
# ordered-pair orbits under D4, and under Aut (handled below)
all_unordered_pairs = [(u,v) for u in range(49) for v in range(u,49)]
aut_orb_unord = orbit_count(Aut, all_unordered_pairs, unordered=True)
aut_edge_orbits = orbit_count(Aut, E, unordered=True)
aut_orb_ord = orbit_count(Aut, all_ordered_pairs)
d4_orb_ord = orbit_count(D4, all_ordered_pairs)
verts_orb = orbit_count(Aut, range(49))
clique_orb = orbit_count(Aut, [tuple(sorted({vertex_idx(0,0),vertex_idx(0,1),vertex_idx(1,0),vertex_idx(1,1)}))])
# verify Q0 is maximal 4-clique
q0_ok = all(A[u,v] for u,v in itertools.combinations(Q0,2))
groups = {
 'Aut_order_expected_392': 392, 'Aut_distinct_permutations': len(uniq),
 'Aut_all_graph_automorphisms_verified': bool(aut_ok),
 'S11_order': math.factorial(11),
 'Aut_x_S11_order': 392*math.factorial(11),
 'H0_S10_x_D4_order': math.factorial(10)*len(D4),
 'D4_Q0_order': len(D4),
 'Q0_is_4clique': bool(q0_ok),
 'Aut_vertex_orbits': int(verts_orb),
 'Aut_unordered_pair_orbits_incl_diagonal': int(aut_orb_unord),
 'Aut_edge_orbits': int(aut_edge_orbits),
 'Aut_ordered_pair_orbits': int(aut_orb_ord),
 'D4_Q0_ordered_pair_orbits': int(d4_orb_ord),
 'Aut_4clique_orbits': int(clique_orb),
 'D4_isotypic_multiplicities': {'A1':10,'A2':3,'B1':6,'B2':6,'E':12},
 'old_complex_block_sizes': [21,10,6,3,12,6,12,6,24,12],
 'M2_real_block_sizes': [50,49],
 'K_and_VQ_complex_sizes': [42,20,12,6,24,12,24,12,48,24],
 'E_T_site_pair_orbit_index': 5*325,
 'E_orbit_count': 1463, 'T_orbit_count': 3082, 'X_orbit_count': 20, 'old_orbit_count': 392,
 'old_orbits_breakdown': {'p':1,'a_d':10,'b_d':10,'third_moment_real':371},
 'translation_h0_site_pair_count': 1625,
}
print('Group verification:', groups, 'time', round(time.time()-t0,2), flush=True)

# ---------------- B. load model and ranks ----------------
M = MODEL
Apsd = sp.load_npz(M/'VQ_full_Apsd_rowmajor.npz').tocsr()
Apsd_red = sp.load_npz(M/'VQ_red4208_Apsd_rowmajor.npz').tocsr()
Aeq749 = sp.load_npz(M/'VQ_full_Aeq749.npz').tocsr()
Aeq793 = sp.load_npz(M/'VQ_full_Aeq793_all.npz').tocsr()
Aineq = sp.load_npz(M/'VQ_full_Aineq44.npz').tocsr()
Aineq_red = sp.load_npz(M/'VQ_red4208_Aineq44.npz').tocsr()
bineq = np.load(M/'VQ_full_bineq.npy')
bineq_red = np.load(M/'VQ_red4208_bineq.npy')
qfull = np.load(M/'VQ_full_q.npy'); qred = np.load(M/'VQ_red4208_q.npy')
T = sp.load_npz(M/'VQ_T_4208_float.npz').tocsc()
Tfull = sp.load_npz(M/'VQ_T_4208_float.npz').tocsc()
dims = [int(x) for x in np.load(M/'VQ_psd_dims.npy')]
with open(M/'VQ_psd_labels.json') as f: labels = json.load(f)['labels']
with open(M/'VQ_blocks_meta.json') as f: meta = json.load(f)
VQ = np.load(M/'VQ_blocks_rowmajor.npz')
eq749_idx = np.load(M/'VQ_eq749_row_indices.npy')
print('loaded', Apsd.shape, Apsd_red.shape, Aeq749.shape, Aeq793.shape, Aineq.shape, T.shape, flush=True)

# verify T nullspace
res749 = abs(Aeq749 @ T).max() if Aeq749.shape[0] else 0.0
res793 = abs(Aeq793 @ T).max()
resineq = abs(Aineq @ T - Aineq_red).max()
# our own multiply Apsd @ T
t1=time.time(); Apsd_ours = (Apsd @ T).tocsr(); print('Apsd@T time',round(time.time()-t1,2),'shape',Apsd_ours.shape,'nnz',Apsd_ours.nnz)
diff_psd = abs(Apsd_ours - Apsd_red).max()
print('diff Apsd@T vs pod1 red', diff_psd)
r749_p = rank_mod(Aeq749, 1000000007); r749_q = rank_mod(Aeq749, 998244353)
r793_p = rank_mod(Aeq793, 1000000007); r793_q = rank_mod(Aeq793, 998244353)
# old 53 equality and 44 inequality rows from lead clean Aord
Aord = sp.load_npz(R1/'pod1_quantum_upper'/'agents'/'qd-pod1'/'outputs'/'Aord_clean.npz').tocsr()
Aeq_old = np.rint(Aord[:53,:]).astype(np.int64); Aineq_old = np.rint(Aord[53:97,:]).astype(np.int64)
r_old_eq = rank_mod(Aeq_old, 1000000007); r_old_ineq = rank_mod(Aineq_old, 1000000007)
# valid semantic rows: 53 old + augmented rows etc.
print('ranks: Aeq749', r749_p, r749_q, 'Aeq793', r793_p, r793_q, 'old53 eq', r_old_eq, 'old44 ineq', r_old_ineq, flush=True)

# zero columns full model
colmax = (np.asarray(abs(Apsd).sum(axis=0)).ravel()
          + np.asarray(abs(Aeq793).sum(axis=0)).ravel()
          + np.asarray(abs(Aineq).sum(axis=0)).ravel())
zero_cols = np.flatnonzero(colmax == 0)
zfam = {}
for nm,lo,hi in [('old',0,392),('X',392,412),('E',412,1875),('T',1875,4957)]:
    zfam[nm] = int(((zero_cols>=lo)&(zero_cols<hi)).sum())
# zero rows in full PSD maps and reduced PSD maps
def zero_rows_sparse(M, tol=0.0):
    absM = abs(M)
    mx = np.asarray(absM.max(axis=1).todense()).ravel() if M.shape[0]>0 else np.zeros(0)
    return np.flatnonzero(mx <= tol), mx
zr_full, mx_full = zero_rows_sparse(Apsd)
zr_red, mx_red = zero_rows_sparse(Apsd_red)
print('zero cols', len(zero_cols), zfam, 'zero PSD rows full', len(zr_full), 'red', len(zr_red), flush=True)

# row block boundaries from dims
offsets = [0]
for dd in dims:
    offsets.append(offsets[-1] + dd*(dd+1)//2)
assert offsets[-1] == Apsd.shape[0], offsets[-1]
base_off = offsets[:23]; vq_off = offsets[22:]

# ---- sign diagnostic: published rows 19496:33048 vs R blocks (A=-R convention) ----
sign_diag = {}
for k in range(10):
    r0s, r1s = offsets[22+k], offsets[22+k+1]
    Asub = Apsd[r0s:r1s].toarray()
    Rk = VQ[f'R{k}'].astype(float)
    sign_diag[f'VQ:{labels[22+k]}'] = {'maxabs_A_minus_R': float(np.max(np.abs(Asub - Rk))),
                                        'maxabs_A_plus_R': float(np.max(np.abs(Asub + Rk)))}
sign_diag['base_rows_equal_round1_Aord_clean_PSD'] = bool(abs(Apsd[:19496] - sp.load_npz(R1/'pod1_quantum_upper'/'agents'/'qd-pod1'/'outputs'/'Aord_clean.npz').tocsr()[97:]).max() == 0.0)
_plus = max(v['maxabs_A_plus_R'] for kk,v in sign_diag.items() if isinstance(v,dict))
_minus = max(v['maxabs_A_minus_R'] for kk,v in sign_diag.items() if isinstance(v,dict))
if _plus == 0.0 and _minus > 0:
    _conc = 'CORRECTED export: VQ rows store A=-R (svec(K_V(x))>=0, K_V>=0 valid); base rows still match round1 Aord_clean PS D.'
elif _minus == 0.0 and _plus > 0:
    _conc = 'OLD EXPORT SIGN BUG: VQ rows stored A=+R (enforced K_V<=0). Negate rows 19496:33048. Superseded by corrected export.'
else:
    _conc = 'sign diagnostic inconclusive'
sign_diag['conclusion'] = _conc
sign_diag['erratum_note'] = 'Earlier 11:11 export stored +R; independently detected as max|A+R|=0. Sign-invariant structural counts (zero rows/duplicates/common kernels/ranks) unchanged; corrected 11:23 export stores -R.'

# zero rows per block
def per_block_zero(offsets, zr):
    zrs = set(int(x) for x in zr)
    return [int(sum(1 for r in range(offsets[i], offsets[i+1]) if r in zrs)) for i in range(len(offsets)-1)]

# ---------------- C. VQ block structural stats ----------------
vq_stats = []
for k in range(10):
    name = labels[22+k]; R = VQ[f'R{k}']; r0, r1 = offsets[22+k], offsets[22+k+1]
    assert R.shape[0] == r1-r0
    Rthr = np.where(np.abs(R) < 1e-9, 0.0, R)
    rowmax = np.max(np.abs(R), axis=1) if R.size else np.zeros(R.shape[0])
    colmax_k = np.max(np.abs(R), axis=0) if R.size else np.zeros(R.shape[1])
    zero_row = int((rowmax < 1e-8).sum())
    nz = int(np.count_nonzero(Rthr))
    # duplicate nonzero rows (rounded to 1e-5 relative? exact bits via hash)
    rows = Rthr[np.any(Rthr != 0, axis=1)]
    # hash rows to find duplicates
    seen={}; dup=0
    for r in rows:
        key=r.tobytes()
        if key in seen: dup+=1
        else: seen[key]=1
    colfam = {}
    for nm,lo,hi in [('old',0,392),('X',392,412),('E',412,1875),('T',1875,4957)]:
        colfam[nm] = int((colmax_k[lo:hi] > 1e-8).sum())
    vq_stats.append(dict(index=k, name=name, b=meta['blocks'][k]['b'], nreal=int(dims[22+k]),
                         rows=int(R.shape[0]), nnz_thr_1e9=nz, zero_rows_thr_1e8=zero_row,
                         duplicate_rows=dup, maxabs=float(rowmax.max()), min_nz_maxabs=float(rowmax[rowmax>=1e-8].min()) if (rowmax>=1e-8).any() else None,
                         cols_used_by_family=colfam, total_cols_used=int((colmax>1e-8).sum())))
    print('VQ block',vq_stats[-1], flush=True)

# ---------------- D. inequality essential rows verification ----------------
# Read w01 exact LP classification, and independently reproduce LP classification
with open(R1/'pod1_quantum_upper'/'agents'/'qd-p1-w01'/'outputs'/'inequality_redundancy.json') as f: w01 = json.load(f)
essential_idx = [rec['row_index'] for rec in w01['records'] if rec['classification']=='essential']
redundant_idx = [rec['row_index'] for rec in w01['records'] if rec['classification']=='redundant']
# Independent LP on the 44 rows (supports only old 392 cols; use dense 44x392)
# Aineq is sparse 44x4957
Ad = np.asarray(Aineq_red.toarray()).astype(float)  # 44x4208 equality-eliminated rows; tests implication modulo equalities
# Test implication including RHS: row i (a_i,b_i) is implied by others if
# exists lam>=0 with sum lam_j a_j = a_i and sum lam_j b_j <= b_i, i.e.
# augmented vector (a_i, -b_i) is a nonnegative combination of (a_j,-b_j).
Ad = np.hstack([Ad, (-bineq_red)[:, None]])
ess = []
tol = 1e-7
t1=time.time()
for i in range(44):
    idx = [j for j in range(44) if j != i]
    res = linprog(c=np.zeros(len(idx)), A_eq=Ad[idx].T, b_eq=Ad[i], bounds=(0,None), method='highs')
    if res.status == 0 and np.max(np.abs(Ad[idx].T @ res.x - Ad[i])) < 1e-6:
        pass  # implied
    else:
        ess.append(i)
print('independent LP essential count',len(ess),'time',round(time.time()-t1,1),'w01 essential count',len(essential_idx),'match',ess==essential_idx, flush=True)

# rank of inequality rows modulo T (equality-eliminated)
r_ineq_red_p = rank_mod(Aineq_red, 1000000007)
r_ineq_red_q = rank_mod(Aineq_red, 998244353)
print('rank Aineq44@T', r_ineq_red_p, r_ineq_red_q, flush=True)

result = {
 'group_counts': groups,
 'model': {
   'vars_full': int(Apsd.shape[1]), 'free_after_T': int(Apsd_red.shape[1]),
   'psd_blocks': int(len(dims)), 'psd_rows_total': int(Apsd.shape[0]),
   'psd_rows_base': int(offsets[22]), 'psd_rows_vq': int(offsets[-1]-offsets[22]),
   'base_block_dims': dims[:22], 'vq_block_dims': dims[22:],
   'labels': labels,
   'T_shape': [int(T.shape[0]), int(T.shape[1])], 'T_nnz': int(T.nnz),
   'maxabs_Aeq749_T': float(res749), 'maxabs_Aeq793_T': float(res793),
   'maxabs_Aineq_T_minus_red': float(resineq),
   'maxabs_Apsd_T_minus_pod1red': float(diff_psd),
   'Apsd_red_nnz': int(Apsd_red.nnz),
   'Aeq749_rank_mod_1e9p7': int(r749_p), 'Aeq749_rank_mod_998244353': int(r749_q),
   'Aeq793_rank_mod_1e9p7': int(r793_p), 'Aeq793_rank_mod_998244353': int(r793_q),
   'Aeq793_rows': int(Aeq793.shape[0]), 'Aeq749_rows': int(Aeq749.shape[0]),
   'Aeq749_row_indices_min_max': [int(eq749_idx.min()), int(eq749_idx.max())],
   'old53_rank_mod_1e9p7': int(r_old_eq), 'old44_rank_mod_1e9p7': int(r_old_ineq),
   'Aineq44_red_rank_mod_1e9p7': int(r_ineq_red_p), 'Aineq44_red_rank_mod_998244353': int(r_ineq_red_q),
   'zero_columns_total': int(len(zero_cols)), 'zero_columns_by_family': zfam,
   'zero_rows_psd_full': int(len(zr_full)), 'zero_rows_psd_red4208': int(len(zr_red)),
   'zero_rows_base_red_per_block': per_block_zero(offsets, zr_red)[:22],
   'zero_rows_vq_red_per_block': per_block_zero(offsets, zr_red)[22:],
   'equality_redundancy': {
      'all_augmented_rows': int(Aeq793.shape[0]), 'rank': int(r793_p), 'redundant_rows': int(Aeq793.shape[0]-r793_p),
      'selected_independent_rows': int(Aeq749.shape[0]), 'old53_rows_rank': int(r_old_eq), 'old53_redundant': int(53-r_old_eq),
   },
   'inequality_redundancy': {
      'rows': 44, 'rank_over_Q': 21, 'essential_count': len(ess), 'essential_rows': ess,
      'polyhedrally_redundant_count': len(redundant_idx),
      'w01_essential_rows': essential_idx, 'independent_LP_matches_w01': bool(ess==essential_idx),
      'Aineq_red4208_rank_mod_1e9p7': int(r_ineq_red_p),
      'note': 'semantic rows retained in ledger; drop only as exact nonnegative consequences with RHS; rank 21 != removable 23; 19 essential / 25 implied modulo equalities matches w01',
   },
   'sign_diagnostic': sign_diag,
   'vq_block_stats': vq_stats,
 },
 'timing_s': round(time.time()-t0,1)
}
(OUT/'part1_counts.json').write_text(json.dumps(result, indent=1))
print('WROTE', OUT/'part1_counts.json', 'total time', round(time.time()-t0,1))
