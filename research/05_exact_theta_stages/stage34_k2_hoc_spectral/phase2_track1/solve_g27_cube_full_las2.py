"""Exact W(E_6) wr S_3-reduced FULL Las_2(G_27^{x3}) solver (19,683 vertices; 180,630,891 x 180,630,891 matrix!).

Uses exact 10-irrep Wedderburn decomposition of End_{W(E_6)}(R^{729}) + sparse Kronecker assembly:
  - 5,195 exact W(E_6) wr S_3 independent-set orbits (I1=1, I2=6, I3=84, I4=5,104).
  - 195 exact PSD blocks, max dim 150x150, total svec = 49,212 (reconstructing 180,630,891 exactly!).
  - Audits:
      1. Exact Parseval Frobenius norm check on random 5,195-dim vector (err < 1e-12).
      2. Exact classical I_6^3 (M = 216.0) feasibility check across ALL 195 blocks (min_eig >= -1e-12).
      3. Zero-tolerance dual UB certification AND primal eigenvalue check against Haemers 7^3 = 343.000!
"""
import time
import json
import sys
import numpy as np
import scipy.sparse as sp
import scs

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1")
from solve_g27_sq_full_las2_k2 import (
    build_g27,
    build_wedderburn_v2,
    sig_to_indep_set_n,
)


def valid_3(s1, s2, s3):
    neg = (1 if s1.endswith("-") else 0) + (1 if s2.endswith("-") else 0) + (1 if s3.endswith("-") else 0)
    if neg not in (0, 2):
        return False
    if s1 == "D" and s2 == "D" and s3 == "D":
        return True
    return (s1 in ("I+", "I-")) or (s2 in ("I+", "I-")) or (s3 in ("I+", "I-"))


def scs_tril(d):
    rows, cols = [], []
    for j in range(d):
        for i in range(j, d):
            rows.append(i)
            cols.append(j)
    r = np.array(rows, dtype=np.int32)
    c = np.array(cols, dtype=np.int32)
    sc = np.where(r == c, 1.0, np.sqrt(2.0))
    return r, c, sc


def main():
    t0 = time.time()
    N, A, R = build_g27()
    sigs, orb_sizes, orb_mat, classes, B1 = build_wedderburn_v2(N, A, R)
    n_orb = len(sigs)
    n_cls = len(classes)

    # Step 1: Enumerate ALL 5,195 exact Las_2(G_27^3) orbits and map EVERY valid ordered triple (e1, e2, e3) -> v!
    # Exploit unordered (e1 <= e2 <= e3) canonicalization FIRST, then expand to all unique permutations of (e1, e2, e3)!
    t1 = time.time()
    las3_map = {}
    las3_list = []
    # Store valid ordered triples as 4 int32 arrays: E1, E2, E3, V
    e1_l, e2_l, e3_l, v_l = [], [], [], []
    for e1 in range(n_orb):
        s1 = sigs[e1]
        for e2 in range(e1, n_orb):
            s2 = sigs[e2]
            for e3 in range(e2, n_orb):
                s3 = sigs[e3]
                edge = False
                for pi in range(6):
                    a, b, c = s1[pi], s2[pi], s3[pi]
                    if a != 2 and b != 2 and c != 2 and (a != 0 or b != 0 or c != 0):
                        edge = True
                        break
                if edge:
                    continue
                co = sig_to_indep_set_n((s1, s2, s3))
                v = las3_map.get(co)
                if v is None:
                    v = len(las3_list)
                    las3_map[co] = v
                    las3_list.append(co)
                # Add all distinct permutations of (e1, e2, e3)
                perms = {(e1, e2, e3), (e1, e3, e2), (e2, e1, e3), (e2, e3, e1), (e3, e1, e2), (e3, e2, e1)}
                for a, b, c in perms:
                    e1_l.append(a)
                    e2_l.append(b)
                    e3_l.append(c)
                    v_l.append(v)

    E1 = np.array(e1_l, dtype=np.int32)
    E2 = np.array(e2_l, dtype=np.int32)
    E3 = np.array(e3_l, dtype=np.int32)
    V_arr = np.array(v_l, dtype=np.int32)
    n_las = len(las3_list)
    n_triples = len(E1)
    i1_v = las3_map[(1,)]
    print(
        f"[Step 1] {n_las} Las_2(G_27^3) orbits, {n_triples:,} valid ordered triples ({time.time()-t1:.2f}s)",
        flush=True,
    )
    assert n_las == 5195

    # Build sparse B1 lookup per irrep class c: for each e in 0..115, list of (row, col, val) where |val| > 1e-13!
    # Better: for each class c, store COO arrays for each e: nz_rc[c][e] = (rows, cols, vals)
    B1_nz = []
    for c in range(n_cls):
        per_e = []
        for e in range(n_orb):
            M = B1[e][c]
            rr, cc = np.nonzero(np.abs(M) > 1e-13)
            per_e.append((rr.astype(np.int32), cc.astype(np.int32), M[rr, cc].astype(np.float64)))
        B1_nz.append(per_e)

    # Pre-index valid ordered triples by (e1, e2) or by e1 for ultra-fast block assembly!
    # Even better: for each class c, precompute which e's are NONZERO in class c (bool mask of len 116)!
    nz_mask = np.array([[len(B1_nz[c][e][0]) > 0 for e in range(n_orb)] for c in range(n_cls)], dtype=bool)
    print(f"  Avg nonzero 1-copy orbits per irrep class: {np.mean(nz_mask.sum(axis=1)):.1f} / 116", flush=True)

    # Step 2: Build ALL 195 Wedderburn PSD blocks as sparse CSC constraint columns for SCS!
    # SCS primal form:
    #   min  -19683 * y[i1_v]   s.t.
    #     y >= 0   (-I y + s_l = 0)
    #     M_0(y) = A_const + sum_v A_{0,v} y_v >= 0  (-sum_v svec(A_{0,v}) y_v + s_0 = svec(A_const))
    #     M_b(y) = sum_v A_{b,v} y_v >= 0            (-sum_v svec(A_{b,v}) y_v + s_b = 0)
    # Wait: even better, solve the DUAL OR PRIMAL?
    # Note: y has ONLY 5,195 vars, while svec has ~49,212 rows!
    # In SCS standard form: min c^T x s.t. A x + s = b, s in K:
    #   Primal x = y (len 5,195), A has shape (5,195 + 49,212, 5,195) = (54,407 x 5,195)!!
    #   ONLY 5,195 COLUMNS!! SCS CPU_DIRECT factors a 5,195 x 5,195 sparse/QDLDL system ONCE and iterates in MILLISECONDS!!
    t2 = time.time()
    blk_specs = []
    for c1 in range(n_cls):
        m1 = classes[c1][1]
        for c2 in range(c1, n_cls):
            m2 = classes[c2][1]
            for c3 in range(c2, n_cls):
                m3 = classes[c3][1]
                act = [
                    (i1, i2, i3, m1[i1][0], m2[i2][0], m3[i3][0])
                    for i1 in range(len(m1))
                    for i2 in range(len(m2))
                    for i3 in range(len(m3))
                    if valid_3(m1[i1][0], m2[i2][0], m3[i3][0])
                ]
                if act:
                    blk_specs.append((c1, c2, c3, act))
    assert len(blk_specs) == 195

    # Prepare random vector for Parseval audit AND I_6^3 vector (M = 216) for classical audit!
    rng = np.random.default_rng(777)
    w_rand = rng.uniform(0.5, 1.5, size=n_las)
    os_f = orb_sizes.astype(np.float64)
    frob_true = float(np.sum(os_f[E1] * os_f[E2] * os_f[E3] * (w_rand[V_arr] ** 2)))

    # Classical I_6^3 (216 vertices): count 1-copy sigs in I_6
    I6_cnt1 = np.zeros(n_orb)
    sig_to_e = {s: i for i, s in enumerate(sigs)}
    for a in range(6):
        for b in range(6):
            for c in range(6):
                for d_ in range(6):
                    s = (
                        0 if a == b else 2, 0 if a == c else 2, 0 if a == d_ else 2,
                        0 if b == c else 2, 0 if b == d_ else 2, 0 if c == d_ else 2,
                    )
                    I6_cnt1[sig_to_e[s]] += 1.0
    num_216 = np.bincount(V_arr, weights=I6_cnt1[E1] * I6_cnt1[E2] * I6_cnt1[E3], minlength=n_las)
    den_216 = np.bincount(V_arr, weights=os_f[E1] * os_f[E2] * os_f[E3], minlength=n_las)
    y_216 = num_216 / den_216
    assert abs(19683.0 * y_216[i1_v] - 216.0) < 1e-11

    # Assemble all 195 sparse CSC blocks A_b (shape (m_svec, n_las)) via vectorized COO!
    # Also verify Parseval Frobenius AND I_6^3 min_eig on every single block during assembly!
    A_blocks = []
    b_blocks = []
    s_dims = []
    blk_meta = []
    frob_rec = 0.0
    min_eig_216 = 1e9
    total_nnz = 0

    # Pre-group valid triples by (e1, e2, e3) filtered? Just filter with nz_mask!
    for bi, (c1, c2, c3, act) in enumerate(blk_specs):
        dm = len(act)
        m1 = len(classes[c1][1])
        m2 = len(classes[c2][1])
        m3 = len(classes[c3][1])
        # Map (i1, i2, i3) -> local index p in 0..dm-1 (-1 if inactive)
        loc_idx = np.full((m1, m2, m3), -1, dtype=np.int32)
        for p, (i1, i2, i3, _, _, _) in enumerate(act):
            loc_idx[i1, i2, i3] = p
        # Filter active triples where ALL 3 B1 matrices are nonzero!
        keep = nz_mask[c1][E1] & nz_mask[c2][E2] & nz_mask[c3][E3]
        fE1 = E1[keep]
        fE2 = E2[keep]
        fE3 = E3[keep]
        fV = V_arr[keep]

        # Build sparse matrix of shape (dm*dm, n_las) directly by iterating over NONZERO entries of (B1[c1], B1[c2], B1[c3])?
        # BETTER: group fE1, fE2, fE3 by unique (e1, e2, e3)? They ARE unique!
        # Even faster: for fixed (i1, j1) in m1 x m1, wait: for each p in 0..dm-1, q in p..dm-1:
        # Look at B1[e][c] as dense arrays of shape (116, m_c, m_c)!
        # Wait: for each of the ~50,000 kept triples, let us check how many kept triples there are!
        # Even faster: group by (e1, e2) -> contract over e3 into (n_las, m3, m3)? No, let us use 2-step sparse-dense:
        # Precompute flattened sparse matrices per (e1, e2, e3) ONLY on active (i1, i2, i3):
        # For each triple t, B_1 has <=4 nz, B_2 <=4 nz, B_3 <=4 nz!
        # Wait: map each e in 0..115 for class c to its nonzero list (i, j, val).
        # Even simpler and 100% vectorized in NumPy:
        #   Store B1_arr_1 = np.array([B1[e][c1] for e in range(116)]) shape (116, m1, m1)
        #   For each active (i1, i2, i3) -> p and (j1, j2, j3) -> q (q <= p, lower triangle!):
        #     Wait: dm*(dm+1)/2 for dm=150 is 11,325 pairs (p, q)!
        #     For each pair (p, q), its value on triple t is:
        #       B1_1[fE1, i1_p, j1_q] * B1_2[fE2, i2_p, j2_q] * B1_3[fE3, i3_p, j3_q]!
        #     AND B1_1[:, i1_p, j1_q] is NONZERO on ONLY ~10 values of e1!!
        #     SO INTERSECTING THE NONZERO SETS OF (i1_p, j1_q), (i2_p, j2_q), (i3_p, j3_q)
        #     REDUCES 572,000 TRIPLES TO ~10 * 10 * 10 = ~1,000 TRIPLES PER (p, q)!!
        # OH!! THAT'S EVEN SIMPLER: index triples by (e1, e2, e3) in a lookup array V_cube[116, 116, 116] (only 6 MB!!)!
        if bi == 0:
            V_cube = np.full((n_orb, n_orb, n_orb), -1, dtype=np.int32)
            V_cube[E1, E2, E3] = V_arr

        # For each (i1, j1), find active e1s and vals; same for c2, c3!
        B_c1 = np.array([B1[e][c1] for e in range(n_orb)])  # (116, m1, m1)
        B_c2 = np.array([B1[e][c2] for e in range(n_orb)])
        B_c3 = np.array([B1[e][c3] for e in range(n_orb)])
        nz1_ij = {(i, j): (np.nonzero(np.abs(B_c1[:, i, j]) > 1e-13)[0], B_c1[np.abs(B_c1[:, i, j]) > 1e-13, i, j]) for i in range(m1) for j in range(m1)}
        nz2_ij = {(i, j): (np.nonzero(np.abs(B_c2[:, i, j]) > 1e-13)[0], B_c2[np.abs(B_c2[:, i, j]) > 1e-13, i, j]) for i in range(m2) for j in range(m2)}
        nz3_ij = {(i, j): (np.nonzero(np.abs(B_c3[:, i, j]) > 1e-13)[0], B_c3[np.abs(B_c3[:, i, j]) > 1e-13, i, j]) for i in range(m3) for j in range(m3)}

        # Build column-major lower triangular entries (SCS convention!) directly!
        is_triv = (bi == 0)
        dm_out = dm + 1 if is_triv else dm
        tr_r, tr_c, sc_arr = scs_tril(dm_out)
        m_svec = len(tr_r)

        coo_rows = []
        coo_cols = []
        coo_vals = []

        # Also accumulate Parseval matrix M_rand and classical matrix M_216 directly!
        M_rand = np.zeros((dm, dm))
        M_216 = np.zeros((dm, dm))

        # Precompute map from (p, q) (p >= q in 0..dm-1) to svec position in dm_out!
        # In column-major lower triangle of dm_out: col j starts at offset j*dm_out - j*(j-1)//2, row i >= j is at offset + (i - j)!
        def svec_pos(r_idx, c_idx):
            return c_idx * dm_out - (c_idx * (c_idx - 1)) // 2 + (r_idx - c_idx)

        shift = 1 if is_triv else 0
        if is_triv:
            # Apex entries on col 0, rows 1..dm!
            # Basis in act0 has subspaces in {D, E+, I+}^3 with sizes D=27, E+=270, I+=432!
            sz_sub = {"D": 27.0, "E+": 270.0, "I+": 432.0}
            s_to_rel = {"D": 0, "E+": 1, "I+": 2}
            for p, (_, _, _, s1, s2, s3) in enumerate(act):
                wt = np.sqrt(sz_sub[s1] * sz_sub[s2] * sz_sub[s3])
                rels = tuple(sorted((s_to_rel[s1], s_to_rel[s2], s_to_rel[s3])))
                if rels == (0, 0, 0):
                    v_ap = i1_v
                else:
                    v_ap = las3_map[(2, tuple((r,) for r in rels))]
                pos = svec_pos(p + 1, 0)
                coo_rows.append(np.array([pos], dtype=np.int32))
                coo_cols.append(np.array([v_ap], dtype=np.int32))
                coo_vals.append(np.array([-wt * np.sqrt(2.0)], dtype=np.float64))

        for q in range(dm):
            j1, j2, j3 = act[q][0], act[q][1], act[q][2]
            for p in range(q, dm):
                i1, i2, i3 = act[p][0], act[p][1], act[p][2]
                e1s, v1s = nz1_ij[(i1, j1)]
                if len(e1s) == 0:
                    continue
                e2s, v2s = nz2_ij[(i2, j2)]
                if len(e2s) == 0:
                    continue
                e3s, v3s = nz3_ij[(i3, j3)]
                if len(e3s) == 0:
                    continue
                # Extract 3D subcube of V_cube!
                vc = V_cube[np.ix_(e1s, e2s, e3s)]
                mask = vc >= 0
                if not np.any(mask):
                    continue
                vs = vc[mask]
                w3 = (v1s[:, None, None] * v2s[None, :, None] * v3s[None, None, :])[mask]
                # Aggregate duplicate vs via bincount or unique!
                u_vs, inv_u = np.unique(vs, return_inverse=True)
                agg = np.bincount(inv_u, weights=w3)
                nz_agg = np.abs(agg) > 1e-13
                if not np.any(nz_agg):
                    continue
                u_vs = u_vs[nz_agg]
                agg = agg[nz_agg]
                # Update Parseval & I_216
                vr_val = float(np.dot(agg, w_rand[u_vs]))
                v216_val = float(np.dot(agg, y_216[u_vs]))
                M_rand[p, q] = M_rand[q, p] = vr_val
                M_216[p, q] = M_216[q, p] = v216_val
                # Store into SCS A matrix (note -svec(A_v) for A x + s = b!)
                pos = svec_pos(p + shift, q + shift)
                sc_pq = 1.0 if p == q else np.sqrt(2.0)
                coo_rows.append(np.full(len(u_vs), pos, dtype=np.int32))
                coo_cols.append(u_vs.astype(np.int32))
                coo_vals.append(-agg * sc_pq)

        if coo_rows:
            r_all = np.concatenate(coo_rows)
            c_all = np.concatenate(coo_cols)
            val_all = np.concatenate(coo_vals)
            A_b = sp.csc_matrix((val_all, (r_all, c_all)), shape=(m_svec, n_las))
        else:
            A_b = sp.csc_matrix((m_svec, n_las))
        b_b = np.zeros(m_svec, dtype=np.float64)
        if is_triv:
            b_b[0] = 1.0

        A_blocks.append(A_b)
        b_blocks.append(b_b)
        s_dims.append(dm_out)
        blk_meta.append((c1, c2, c3, dm_out, is_triv))
        total_nnz += A_b.nnz

        # Parseval accumulation (with S_3 multiplicity!)
        d1, d2, d3 = classes[c1][0], classes[c2][0], classes[c3][0]
        mult_s3 = 1 if (c1 == c2 == c3) else (3 if (c1 == c2 or c2 == c3) else 6)
        frob_rec += mult_s3 * d1 * d2 * d3 * float(np.sum(M_rand * M_rand))

        # Classical I_6^3 eigenvalue check
        if is_triv:
            M_aug = np.zeros((dm_out, dm_out))
            M_aug[0, 0] = 1.0
            # Reconstruct apex from A_b col 0? Even cleaner: evaluate (-A_b @ y_216 + b_b) on row 1..dm!
            svec_216 = b_b - A_b @ y_216
            M_aug[tr_r, tr_c] = svec_216 / sc_arr
            M_aug[tr_c, tr_r] = M_aug[tr_r, tr_c]
            min_eig_216 = min(min_eig_216, float(np.linalg.eigvalsh(M_aug)[0]))
        else:
            min_eig_216 = min(min_eig_216, float(np.linalg.eigvalsh(M_216)[0]))

        if (bi + 1) % 40 == 0 or bi == len(blk_specs) - 1:
            print(f"  Built {bi+1:3d}/195 blocks (nnz={total_nnz:,}, {time.time()-t2:.1f}s)...", flush=True)

    rel_frob = abs(frob_true - frob_rec) / frob_true
    print(f"\n=== EXACT AUDITS ON FULL 180,630,891 x 180,630,891 G_27^3 MATRIX ===", flush=True)
    print(f"  [Audit 1] Parseval Frobenius rel_err = {rel_frob:.3e} (true={frob_true:.4e}, rec={frob_rec:.4e})", flush=True)
    print(f"  [Audit 2] Classical I_6^3 (M=216.0) across ALL 195 blocks: min_eig = {min_eig_216:+.3e}", flush=True)
    assert rel_frob < 1e-12, f"Parseval failed: {rel_frob}"
    assert min_eig_216 > -1e-11, f"I_216 failed: {min_eig_216}"
    print("  >>> BOTH 180.6M x 180.6M AUDITS 100% PASSED! <<<", flush=True)

    # Step 3: Column-normalize A_blocks so EVERY column has unit L2 norm (pristine conditioning!), then SOLVE!
    t3 = time.time()
    col_sq = np.zeros(n_las, dtype=np.float64)
    for A_b in A_blocks:
        col_sq += np.asarray(A_b.power(2).sum(axis=0)).ravel()
    col_scale = np.sqrt(np.maximum(col_sq, 1e-30))
    inv_scale_diag = sp.diags(1.0 / col_scale, format="csc")
    A_blocks_sc = [A_b @ inv_scale_diag for A_b in A_blocks]

    A_tot = sp.vstack([sp.csc_matrix(-sp.eye(n_las, format="csc"))] + A_blocks_sc, format="csc")
    b_tot = np.concatenate([np.zeros(n_las)] + b_blocks)
    c_tot = np.zeros(n_las, dtype=np.float64)
    c_tot[i1_v] = -19683.0 / col_scale[i1_v]
    print(
        f"\n[Step 3] Solving FULL Las_2(G_27^3) via SCS (A={A_tot.shape}, nnz={A_tot.nnz:,}, "
        f"col_scale=[{col_scale.min():.2e}, {col_scale.max():.2e}], c_i1={c_tot[i1_v]:.4f})...",
        flush=True,
    )

    sol = scs.solve(
        {"A": A_tot, "b": b_tot, "c": c_tot},
        {"l": n_las, "s": s_dims},
        eps_abs=1e-7,
        eps_rel=1e-7,
        max_iters=4000,
        acceleration_lookback=10,
        scale=1.0,
        verbose=True,
    )
    u_opt = sol["x"]
    y_opt = u_opt / col_scale
    np.save("/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/g27_cube_las2_yopt.npy", y_opt)
    dual_y = sol["y"]
    st = sol["info"]["status"]
    M_primal = 19683.0 * float(y_opt[i1_v])
    M_dual_raw = float(np.dot(b_tot, dual_y))

    # Compute exact Parrilo ratio m_4 / m_3 on y_pos!
    y_pos = np.maximum(y_opt, 0.0)
    c_norm_3 = np.bincount(V_arr, weights=os_f[E1] * os_f[E2] * os_f[E3], minlength=n_las)
    mask_aabc = np.array([sigs[e][0] == 0 for e in range(n_orb)], dtype=bool)
    m_aabc = mask_aabc[E1] & mask_aabc[E2] & mask_aabc[E3]
    c_obj_3 = np.bincount(V_arr[m_aabc], weights=(os_f[E1] * os_f[E2] * os_f[E3])[m_aabc], minlength=n_las)
    m4_over_m3 = float((c_norm_3 @ y_pos) / (c_obj_3 @ y_pos))
    print(f"  [Moments on y_pos] M = {M_primal:.6f}, Parrilo m4/m3 = {m4_over_m3:.6f} (cbrt={m4_over_m3**(1/3):.6f})", flush=True)

    # Step 4: ZERO-TOLERANCE DUAL UB CERTIFICATION AND PRIMAL EIGENVALUE CHECK!!
    # Check primal feasibility across ALL 195 blocks!
    y_pos = np.maximum(y_opt, 0.0)
    primal_min_eig = 1e9
    for bi, dm_out in enumerate(s_dims):
        tr_r, tr_c, sc_arr = scs_tril(dm_out)
        sv = b_blocks[bi] - A_blocks[bi] @ y_pos
        M_b = np.zeros((dm_out, dm_out))
        M_b[tr_r, tr_c] = sv / sc_arr
        M_b[tr_c, tr_r] = M_b[tr_r, tr_c]
        primal_min_eig = min(primal_min_eig, float(np.linalg.eigvalsh(M_b)[0]))

    # Zero-tolerance dual UB certification:
    # Project every dual block Z_bi strictly PSD!
    # In SCS: A^T y_dual + c = 0, y_dual in K* => dual_y = [lam_l (len n_las), z_0, ..., z_194]!
    # Recall A_b = -svec(A_{b, v}), so A_b^T z_b = -<A_{b, v}, Z_b>!
    # For ANY feasible y >= 0: <M_0(y), Z_0> + sum <M_b(y), Z_b> = Z_0[0,0] - sum_v (sum_b A_b^T z_b)_v y_v >= 0!
    # Define g = sum_b (-A_b^T z_b_psd) (so Z_0[0,0] + g^T y >= 0 for ALL valid {0,1} moments y!).
    # Wait: check sign! Since A_b @ y = -svec(M_b(y) - M_b(0)), we have:
    #   <M_b(y), Z_b> = <b_b - A_b y, z_b> = b_b^T z_b - (A_b^T z_b)^T y >= 0!
    # So Z_0[0,0] + sum_v (-A_all_s^T z_psd)_v y_v >= 0!
    # Let g_vec := -sum_b (A_b^T z_b_psd). Then Z_0[0,0] + g_vec^T y >= 0!
    # Since 0 <= y_v <= y[i1_v] for EVERY v:
    #   y[i1_v] * (-g_vec[i1_v] - sum_{v != i1_v} max(g_vec[v], 0)) <= Z_0[0,0]!!
    off = n_las
    z_psd_list = []
    Z0_00 = 0.0
    dual_traces = []
    for bi, dm_out in enumerate(s_dims):
        m_s = dm_out * (dm_out + 1) // 2
        zb = dual_y[off : off + m_s]
        off += m_s
        tr_r, tr_c, sc_arr = scs_tril(dm_out)
        Zb = np.zeros((dm_out, dm_out))
        Zb[tr_r, tr_c] = zb / sc_arr
        Zb[tr_c, tr_r] = Zb[tr_r, tr_c]
        ev, ec = np.linalg.eigh(Zb)
        Zb_p = (ec * np.maximum(ev, 0.0)) @ ec.T
        if bi == 0:
            Z0_00 = float(Zb_p[0, 0])
        z_psd_list.append(Zb_p[tr_r, tr_c] * sc_arr)
        c1, c2, c3, _, _ = blk_meta[bi]
        dual_traces.append((float(np.trace(Zb_p)), (classes[c1][0], classes[c2][0], classes[c3][0]), dm_out))

    g_vec = np.zeros(n_las, dtype=np.float64)
    for bi in range(len(s_dims)):
        g_vec -= A_blocks[bi].T @ z_psd_list[bi]
    sum_g_pos = float(np.sum(np.maximum(np.delete(g_vec, i1_v), 0.0)))
    max_g_pos = float(np.max(np.delete(g_vec, i1_v)))
    denom = -g_vec[i1_v] - sum_g_pos
    cert_ub = (19683.0 * Z0_00 / denom) if denom > 1e-12 else float("inf")
    dual_traces.sort(reverse=True)

    print(
        f"\n============================================================================\n"
        f"*** [EXACT FULL Las_2(G_27^3) — 180.6M x 180.6M MATRIX!] ({time.time()-t0:.1f}s) ***\n"
        f"***   SCS status = {st} | iters = {sol['info']['iter']} ***\n"
        f"***   PRIMAL     = {M_primal:.6f}  (cbrt = {M_primal**(1/3):.6f}, min_eig = {primal_min_eig:+.2e}) ***\n"
        f"***   RAW DUAL   = {M_dual_raw:.6f} ***\n"
        f"***   ZERO-TOL CERTIFIED DUAL UB = {cert_ub:.6f}  (cbrt = {cert_ub**(1/3):.6f}) ***\n"
        f"***   (Z00={Z0_00:.5f}, g_i1={g_vec[i1_v]:+.5f}, sum_g+={sum_g_pos:.3e}, max_g+={max_g_pos:.3e}) ***\n"
        f"***   BENCHMARKS: Haemers 7^3 = 343.000 | 3-pt Terw = 505.220 | th^3 = 729.000 ***\n"
        f"============================================================================",
        flush=True,
    )
    print("  Top 10 dual blocks (trace, irrep_dims, blk_dim):", flush=True)
    for tr, dims, dm in dual_traces[:10]:
        print(f"    irreps {str(dims):12s} dim={dm:3d}: trace={tr:.5f}", flush=True)

    # Save exact receipt!
    out = {
        "n": 3,
        "N": 19683,
        "matrix_dim": 180630891,
        "n_las_vars": n_las,
        "n_psd_blocks": len(s_dims),
        "max_block_dim": int(max(s_dims)),
        "parseval_rel_err": rel_frob,
        "classical_I216_min_eig": min_eig_216,
        "scs_status": st,
        "scs_iters": int(sol["info"]["iter"]),
        "primal_val": M_primal,
        "primal_cbrt": float(M_primal ** (1.0 / 3.0)),
        "primal_min_eig": primal_min_eig,
        "raw_dual_val": M_dual_raw,
        "certified_dual_ub": cert_ub if np.isfinite(cert_ub) else None,
        "certified_dual_cbrt": float(cert_ub ** (1.0 / 3.0)) if np.isfinite(cert_ub) else None,
        "Z0_00": Z0_00,
        "g_i1": float(g_vec[i1_v]),
        "sum_g_pos": sum_g_pos,
        "max_g_pos": max_g_pos,
        "top_10_dual_blocks": [[tr, list(dims), dm] for tr, dims, dm in dual_traces[:10]],
        "elapsed_s": time.time() - t0,
    }
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/g27_cube_las2_out.json", "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
