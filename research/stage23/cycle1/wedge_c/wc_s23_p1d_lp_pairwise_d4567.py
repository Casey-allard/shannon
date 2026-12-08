#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 1, Probe 1d (`wc_s23_p1d_lp_pairwise_d4567.py`)

EXACT CONVEX LP / QP CUTTING-PLANE SOLVER for compact zero-float Q(cos pi/7)
3-point `SA_3 + 3-pt 2^d-Cliques + 3-pt MET = exact theta(C_7)^d` certificates
for ALL d = 4, 5, 6, 7 (proving ALL d >= 4 by Frobenius `{4, 5, 6, 7}`)!

Model A (Ultra-compact Pairwise Linear, ONLY m(m+1)/2 = 465 / 1275 / 3003 / 6328 vars!):
  P_3(0, x, y) = 1[{0,x,y} IS] * (W[i, j] + W[j, k] + W[k, i])
  with W symmetric and W[i, j] >= eps > 0!
  (Or weighted: P_3(0,x,y) = (q_i q_j q_k) * (W[i,j] + W[j,k] + W[k,i]),
   or scaled by Sinkhorn lam_i*lam_j*lam_k so W[i,j] is O(1) ~ 1/3!)

Let's scale by Sinkhorn `lam_i * lam_j * lam_k` (rounded to pure rationals `lam_num/den`!):
  P_3(0, x, y) = lam_i * lam_j * lam_k * (W[i, j] + W[j, k] + W[k, i])
  - Purely LINEAR in the m(m+1)/2 symmetric entries W[i, j] >= eps!
  - O(1) well-conditioned (W ~ 1/3 everywhere)!
  - Once HiGHS/CLARABEL finds t* < 0.99, round off-diagonal W[i,j] to pure rationals,
    and solve the TINY m x m diagonal/additive shift `(a_i + a_j + a_k)` EXACTLY in Q(cos pi/7)
    (which just shifts W[i, j] -> W[i, j] + (a_i + a_j)/2 — STILL EXACTLY OF THE SAME FORM!!)!
"""
import json
import math
import os
import time
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix, lil_matrix

from wc_s23_p1_all_d_ge4_p3_certs import (
    CERT_PATH, OUT_DIR, THETA_QC,
    build_orbit_grid_and_T, qc_add, qc_sub, qc_scale, qc_mul, qc_pow, qc_iv, qc_float,
    solve_rational_linear_system,
)


def solve_pairwise_lp_and_certify(d, cert_data, c_lo, c_hi, c_f, target_t=0.985, max_rounds=35):
    t0 = time.time()
    print(f"\n================ PAIRWISE LP SOLVER d = {d} ================", flush=True)
    orbs, reps, orb_sizes, orb_grid, T = build_orbit_grid_and_T(d)
    m = len(orbs)
    dim_rec = cert_data["dims"][f"d={d}"]
    q_qc = [tuple(Fraction(x) for x in dim_rec["q_exact_qc"][str(o)]) for o in orbs]
    q_f = np.array([qc_float(a, c_f) for a in q_qc], dtype=np.float64)

    theta_d_qc = qc_pow(THETA_QC, d)
    th_m2_qc = qc_sub(theta_d_qc, (Fraction(2), Fraction(0), Fraction(0)))
    th_m2_f = qc_float(th_m2_qc, c_f)
    rhs_f = th_m2_f * q_f
    rhs_qc = [qc_mul(th_m2_qc, q_qc[i]) for i in range(m)]
    T_f = T.astype(np.float64)
    axes = tuple(range(d))

    # 1. Compute clean pure-rational Sinkhorn baseline lam_i = lam_num[i] / lam_den
    lam = np.power(q_f, 2.0 / 3.0)
    for _ in range(80):
        S = np.einsum("ijk,j,k->i", T_f, lam, lam)
        lam *= np.power(rhs_f / (lam * S), 0.35)
    lam_den = 1000
    lam_num = [max(1, int(round(x * lam_den))) for x in lam]
    lam_r = np.array(lam_num, dtype=np.float64) / lam_den

    # Pair indexing for symmetric m x m matrix W: idx(a, b) for a <= b in 0..n_pair-1
    pair_idx = np.zeros((m, m), dtype=np.int32)
    pairs = []
    for a in range(m):
        for b in range(a, m):
            idx = len(pairs)
            pairs.append((a, b))
            pair_idx[a, b] = pair_idx[b, a] = idx
    n_pair = len(pairs)
    # Variables: [W_0, ..., W_{n_pair-1}, t] (len = n_pair + 1)
    # P_3(i, j, k) = lam_r[i] * lam_r[j] * lam_r[k] * (W[i, j] + W[j, k] + W[k, i])

    # Build exact marginal equality matrix A_eq (m x (n_pair + 1)):
    # sum_{j,k} T[i,j,k] * lam_i lam_j lam_k * (W[i,j] + W[j,k] + W[k,i]) = rhs_f[i]
    # Note symmetry in j, k: sum_{j,k} T[i,j,k] lam_i lam_j lam_k (2 W[i,j] + W[j,k])
    W_base = T_f * lam_r[:, None, None] * lam_r[None, :, None] * lam_r[None, None, :]
    A_eq = lil_matrix((m, n_pair + 1), dtype=np.float64)
    for i in range(m):
        # Coeff of W[i, j] from 2 * sum_k W_base[i, j, k]
        row_j = 2.0 * W_base[i].sum(axis=1)  # shape (m,)
        for j in range(m):
            if row_j[j] != 0.0:
                A_eq[i, pair_idx[i, j]] += row_j[j]
        # Coeff of W[j, k] from W_base[i, j, k]
        # For j == k: += W_base[i, j, j]; for j < k: += 2 * W_base[i, j, k]
        M_i = W_base[i]
        for j in range(m):
            if M_i[j, j] != 0.0:
                A_eq[i, pair_idx[j, j]] += M_i[j, j]
            nz_k = np.nonzero(M_i[j, j + 1:])[0] + (j + 1)
            for k in nz_k:
                A_eq[i, pair_idx[j, k]] += 2.0 * M_i[j, k]
    A_eq_csc = A_eq.tocsc()

    # Objective: minimize t (last variable!)
    c_obj = np.zeros(n_pair + 1, dtype=np.float64)
    c_obj[n_pair] = 1.0
    eps_W = 0.01  # Strictly positive floor W[a,b] >= 0.01 (so P_3 > 0 everywhere!)
    bounds = [(eps_W, 5.0)] * n_pair + [(0.0, 2.0)]

    # Start with W = 1/3 everywhere and collect violating 2^d-cliques via cutting planes!
    W_cur = np.full((m, m), 1.0 / 3.0, dtype=np.float64)
    cube_offsets = np.array(list(np.ndindex((2,) * d)), dtype=np.int32)
    cut_rows = []
    cut_sigs = set()

    def add_clique_cut(i, coords_h, orb_grid_arr, diff_grid_arr):
        added = 0
        lam_i_over_q = lam_r[i] / q_f[i]
        for c_pt in coords_h:
            sig = (i, tuple(int(v) for v in c_pt))
            if sig in cut_sigs:
                continue
            cut_sigs.add(sig)
            pts = (c_pt[None, :] + cube_offsets) % 7
            pts_idx = tuple(pts[:, ax] for ax in range(d))
            oys = orb_grid_arr[pts_idx]
            ods = diff_grid_arr[pts_idx]
            mask = (oys >= 0) & (ods >= 0)
            if not np.any(mask):
                continue
            row = {}
            for oy, od in zip(oys[mask].tolist(), ods[mask].tolist()):
                w = lam_i_over_q * lam_r[oy] * lam_r[od]
                p1 = int(pair_idx[i, oy])
                p2 = int(pair_idx[oy, od])
                p3 = int(pair_idx[od, i])
                row[p1] = row.get(p1, 0.0) + w
                row[p2] = row.get(p2, 0.0) + w
                row[p3] = row.get(p3, 0.0) + w
            row[n_pair] = -1.0  # sum <= t
            cut_rows.append(row)
            added += 1
        return added

    best_max_clq = 1e9
    best_W = None
    max_cuts_per_orb = 15 if d <= 5 else (10 if d == 6 else 8)

    for rd in range(max_rounds):
        P = (lam_r[:, None, None] * lam_r[None, :, None] * lam_r[None, None, :]
             * (W_cur[:, :, None] + W_cur[None, :, :] + W_cur[:, None, :]))
        max_clq = 0.0
        worst_i = -1
        new_cuts = 0
        cut_thr = min(0.995, target_t) if rd == 0 else max(target_t, 0.995 * t_lp if rd > 0 else target_t)
        # Actually always cut anything > min(max_clq - 0.005, max(target_t, t_lp + 1e-4))
        for i, rep in enumerate(reps):
            diff_grid = np.roll(orb_grid, shift=rep, axis=axes)
            valid = (orb_grid >= 0) & (diff_grid >= 0)
            val = np.zeros(orb_grid.shape, dtype=np.float64)
            val[valid] = P[i, orb_grid[valid], diff_grid[valid]] / q_f[i]
            bs = val
            for ax in range(d):
                bs = bs + np.roll(bs, shift=-1, axis=ax)
            mx = float(bs.max())
            if mx > max_clq:
                max_clq = mx
                worst_i = i
            thr_i = max(target_t, (t_lp + 1e-4) if rd > 0 else 0.99)
            if mx > thr_i:
                flat_bs = bs.ravel()
                hot_idx = np.nonzero(flat_bs > thr_i)[0]
                if hot_idx.size > max_cuts_per_orb:
                    sel = np.argpartition(flat_bs[hot_idx], -max_cuts_per_orb)[-max_cuts_per_orb:]
                    hot_idx = hot_idx[sel]
                coords = np.column_stack(np.unravel_index(hot_idx, orb_grid.shape))
                new_cuts += add_clique_cut(i, coords, orb_grid, diff_grid)

        if max_clq < best_max_clq:
            best_max_clq = max_clq
            best_W = W_cur.copy()

        print(f"  [d={d} rd={rd:2d}] max_clq={max_clq:.6f} (best={best_max_clq:.6f}, orb {orbs[worst_i]}), "
              f"+{new_cuts} cuts (tot={len(cut_rows)})", flush=True)
        if max_clq < 0.993 and rd >= 1:
            # Check if already well below 1.0!
            if max_clq <= target_t or new_cuts == 0:
                break
        if new_cuts == 0:
            break

        # Build sparse A_ub from cut_rows
        n_c = len(cut_rows)
        rows_i, cols_j, vals_v = [], [], []
        for r_idx, r_dict in enumerate(cut_rows):
            for col, val in r_dict.items():
                rows_i.append(r_idx); cols_j.append(col); vals_v.append(val)
        A_ub = csc_matrix((vals_v, (rows_i, cols_j)), shape=(n_c, n_pair + 1))
        b_ub = np.zeros(n_c, dtype=np.float64)

        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq_csc, b_eq=rhs_f,
                      bounds=bounds, method="highs")
        if not res.success:
            print(f"  [d={d} rd={rd:2d}] HiGHS failed: {res.message}", flush=True)
            break
        t_lp = float(res.x[n_pair])
        W_vec = res.x[:n_pair]
        for idx, (a, b) in enumerate(pairs):
            W_cur[a, b] = W_cur[b, a] = W_vec[idx]
        if rd % 3 == 0 or t_lp > 0.999:
            print(f"       -> HiGHS LP t_lp={t_lp:.6f}, W in [{W_vec.min():.4f}, {W_vec.max():.4f}]", flush=True)
        if t_lp >= 1.0 - 1e-6:
            print(f"  [d={d}] Pairwise linear LP lower bound t_lp={t_lp:.6f} >= 1.0! Stopping early.", flush=True)
            break

    print(f"  [d={d}] Pairwise LP finished: best_max_clq={best_max_clq:.6f} in {time.time()-t0:.2f}s", flush=True)
    if best_max_clq >= 0.998:
        return {"d": d, "status": "PAIRWISE_LP_GE_1", "best_max_clq": best_max_clq, "t_lp": t_lp if 't_lp' in locals() else None}

    # --- EXACT ZERO-FLOAT Q(cos pi/7) CERTIFICATION! ---
    # Round best_W to pure rationals W0 = W0_num / W_den, then solve exact Q(c) additive shift
    #   W_exact[i, j] = W0[i, j] + (a_i + a_j)/2
    # so that W_exact[i,j] + W_exact[j,k] + W_exact[k,i] = (W0[i,j]+W0[j,k]+W0[k,i]) + (a_i + a_j + a_k)
    # matches ALL m marginals IDENTICALLY in Q(cos pi/7)!
    W_den = 100000
    W0_num = np.rint(best_W * W_den).astype(np.int64)
    W0_num = np.maximum(1, (W0_num + W0_num.T) // 2)
    W0_f = W0_num.astype(np.float64) / W_den

    # Check float residual shift a_f first!
    cur_marg_f = np.einsum("ijk,i,j,k->i",
                           T_f * (W0_f[:, :, None] + W0_f[None, :, :] + W0_f[:, None, :]),
                           lam_r, lam_r, lam_r)
    M_shift = 2.0 * W_base.sum(axis=2)
    M_shift[np.arange(m), np.arange(m)] += W_base.sum(axis=(1, 2))
    a_f = np.linalg.solve(M_shift, rhs_f - cur_marg_f)
    print(f"  [d={d}] Exact shift a_f in [{a_f.min():.2e}, {a_f.max():.2e}], min(W0 + (ai+aj)/2)={np.min(W0_f + 0.5*(a_f[:,None]+a_f[None,:])):.6f}", flush=True)

    # Exact integer matrix A_rat for (a_i + a_j + a_k) scaled by lam_den^3!
    t_sol = time.time()
    lam_den3 = Fraction(lam_den) ** 3
    A_rat = [[Fraction(0)] * m for _ in range(m)]
    cur_marg_int = [0] * m
    T_list = T.tolist()
    W0_list = W0_num.tolist()
    for i in range(m):
        li = lam_num[i]
        Ti = T_list[i]
        W0i = W0_list[i]
        diag_acc = 0
        cm_i = 0
        for j in range(m):
            lj = lam_num[j]
            Tij = Ti[j]
            w0ij = W0i[j]
            W0j = W0_list[j]
            sk = 0
            sw = 0
            for k in range(m):
                tv = Tij[k]
                if tv:
                    lk = lam_num[k]
                    sk += tv * lk
                    sw += tv * lk * (w0ij + W0j[k] + W0i[k])
            if sk:
                wij = li * lj * sk
                diag_acc += wij
                A_rat[i][j] += Fraction(2 * wij)
                cm_i += li * lj * sw
        A_rat[i][i] += Fraction(diag_acc)
        cur_marg_int[i] = cm_i  # scaled by lam_den^3 * W_den

    # Exact RHS for A_rat * a = lam_den^3 * rhs_qc - cur_marg_int / W_den
    B_cols = [[], [], []]
    for i in range(m):
        B_cols[0].append(rhs_qc[i][0] * lam_den3 - Fraction(cur_marg_int[i], W_den))
        B_cols[1].append(rhs_qc[i][1] * lam_den3)
        B_cols[2].append(rhs_qc[i][2] * lam_den3)
    X_cols = solve_rational_linear_system(A_rat, B_cols)
    a_qc = [(X_cols[0][i], X_cols[1][i], X_cols[2][i]) for i in range(m)]
    print(f"  [d={d}] Exact Q(c) {m}x{m} shift solve finished in {time.time()-t_sol:.2f}s!", flush=True)

    # --- 100% ZERO-FLOAT Q(c) AUDIT ---
    # 1. Exact Q(c) marginals (m/m identical)
    for i in range(m):
        acc = (Fraction(cur_marg_int[i], W_den), Fraction(0), Fraction(0))
        for j in range(m):
            if A_rat[i][j] != 0:
                acc = qc_add(acc, qc_scale(a_qc[j], A_rat[i][j]))
        assert acc == qc_scale(rhs_qc[i], lam_den3), f"d={d} marginal mismatch at {i}!"

    # 2. Exact intervals for a_o and q_o
    a_lo, a_hi, q_lo, q_hi = [], [], [], []
    for i in range(m):
        lo, hi = qc_iv(a_qc[i], c_lo, c_hi)
        a_lo.append(lo); a_hi.append(hi)
        qlo, qhi = qc_iv(q_qc[i], c_lo, c_hi)
        q_lo.append(qlo); q_hi.append(qhi)

    # Check strict positivity of W_exact[i, j] = W0[i, j] + (a_i + a_j)/2 for ALL pairs (i, j)!
    min_W_lo = Fraction(10**9)
    for i in range(m):
        for j in range(i, m):
            w_lo = Fraction(W0_list[i][j], W_den) + (a_lo[i] + a_lo[j]) / 2
            if w_lo < min_W_lo:
                min_W_lo = w_lo
    assert min_W_lo > 0, f"d={d} min_W_lo={float(min_W_lo)} <= 0!"

    # 3. Exact ZERO-FLOAT integer upper bound for ALL m * 7^d 3-point 2^d-cliques AND pointwise max(P_3/q_x)!
    t_clq = time.time()
    P_SCALE = 10 ** 12
    S_A = 10 ** 9   # scale for W0 + a_hi
    S_C = 10 ** 9
    def frac_ceil_mul(fr, scale):
        # works for any sign of fr!
        num = fr.numerator * scale
        den_f = fr.denominator
        if num >= 0:
            return (num + den_f - 1) // den_f
        else:
            return -((-num) // den_f)

    # W0_scaled[i][j] = W0_num[i][j] * (S_A // W_den) (EXACT since S_A = 10^9 divisible by W_den = 10^5!)
    assert S_A % W_den == 0
    W0_S = [[W0_list[i][j] * (S_A // W_den) for j in range(m)] for i in range(m)]
    A_hi_int = [frac_ceil_mul(a_hi[j], S_A) for j in range(m)]
    inv_q_hi_int = [frac_ceil_mul(Fraction(1) / q_lo[i], S_C) for i in range(m)]
    DEN_TOT = S_C * S_A * (lam_den ** 3)

    global_clq_hi_int = 0
    global_pt_hi_int = 0
    worst_orb_exact = -1
    for i, rep in enumerate(reps):
        ci_P = inv_q_hi_int[i] * lam_num[i] * P_SCALE
        ai = A_hi_int[i]
        W0i = W0_S[i]
        U_mat = np.zeros((m, m), dtype=np.int64)
        for j in range(m):
            base_j = ci_P * lam_num[j]
            aij = ai + A_hi_int[j]
            w0ij = W0i[j]
            W0j = W0_S[j]
            row = U_mat[j]
            for k in range(m):
                s_val = w0ij + W0j[k] + W0i[k] + aij + A_hi_int[k]
                assert s_val > 0
                num = base_j * lam_num[k] * s_val
                v_int = (num + DEN_TOT - 1) // DEN_TOT
                row[k] = v_int
                if T_list[i][j][k] and v_int > global_pt_hi_int:
                    global_pt_hi_int = v_int
        diff_grid = np.roll(orb_grid, shift=rep, axis=axes)
        valid = (orb_grid >= 0) & (diff_grid >= 0)
        val_int = np.zeros(orb_grid.shape, dtype=np.int64)
        val_int[valid] = U_mat[orb_grid[valid], diff_grid[valid]]
        bs = val_int
        for ax in range(d):
            bs = bs + np.roll(bs, shift=-1, axis=ax)
        mx = int(bs.max())
        if mx > global_clq_hi_int:
            global_clq_hi_int = mx
            worst_orb_exact = i

    max_clq_hi_exact = Fraction(global_clq_hi_int, P_SCALE)
    max_p3_over_q_hi = Fraction(global_pt_hi_int, P_SCALE)
    max_2q_hi = 2 * max(q_hi)
    assert max_p3_over_q_hi < Fraction(1, 2), f"d={d} max_p3_over_q_hi >= 0.5!"
    assert max_2q_hi < Fraction(1), f"d={d} max_2q_hi >= 1!"
    assert max_clq_hi_exact < Fraction(1), f"d={d} EXACT max_clq_hi={float(max_clq_hi_exact)} >= 1!"

    print(f"  [d={d}] *** 100% ZERO-FLOAT Q(c) PASS in {time.time()-t0:.2f}s (clq check {time.time()-t_clq:.2f}s) ***", flush=True)
    print(f"        m={m} orbits | n_pair={n_pair} | marginals: {m}/{m} IDENTICAL in Q(c) | min_W_lo={float(min_W_lo):.6f} > 0", flush=True)
    print(f"        max(P_3/q_x) <= {float(max_p3_over_q_hi):.6f} < 0.50 (SA_3+MET strict!)", flush=True)
    print(f"        max 2^d-clq across ALL {m * (7**d):,} 3-pt cliques <= {float(max_clq_hi_exact):.9f} < 1.0 (worst orb {orbs[worst_orb_exact]})", flush=True)

    return {
        "d": d,
        "status": "ZERO_FLOAT_PASS",
        "m_orbits": m,
        "n_pair": n_pair,
        "orbits": [list(o) for o in orbs],
        "lam_den": lam_den,
        "lam_num": lam_num,
        "W0_den": W_den,
        "W0_num_upper_tri": [W0_list[i][i:] for i in range(m)],
        "a_shift_exact_qc": [[str(x[0]), str(x[1]), str(x[2])] for x in a_qc],
        "min_W_lo": float(min_W_lo),
        "max_p3_over_q_hi": float(max_p3_over_q_hi),
        "max_2q_hi": float(max_2q_hi),
        "max_clq_hi_exact_str": f"{global_clq_hi_int}/{P_SCALE}",
        "max_clq_hi_float": float(max_clq_hi_exact),
        "worst_clq_orbit": list(orbs[worst_orb_exact]),
        "total_3pt_cliques_checked": m * (7 ** d),
    }


def main():
    t_all = time.time()
    with open(CERT_PATH) as f:
        cert_data = json.load(f)
    c_lo = Fraction(cert_data["c_bracket"][0])
    c_hi = Fraction(cert_data["c_bracket"][1])
    c_f = math.cos(math.pi / 7.0)

    results = {
        "c_bracket": cert_data["c_bracket"],
        "ansatz": "P_3(0,x,y) = 1[{0,x,y} IS] * lam_i * lam_j * lam_k * (W0[i,j]+W0[j,k]+W0[k,i] + a_i+a_j+a_k)",
        "dims": {},
    }
    targets = {4: 0.995, 5: 0.985, 6: 0.970, 7: 0.950}
    for d in [4, 5, 6, 7]:
        rec = solve_pairwise_lp_and_certify(d, cert_data, c_lo, c_hi, c_f, target_t=targets[d], max_rounds=40)
        results["dims"][f"d={d}"] = rec

    out_path = os.path.join(OUT_DIR, "wc_s23_p3_all_d4567_exact_cert.json")
    with open(out_path, "w") as f:
        json.dump(results, f)
    sz = os.path.getsize(out_path)
    print(f"\n=== SAVED {out_path} ({sz/1024:.1f} KB) in {time.time()-t_all:.2f}s ===", flush=True)
    for d in [4, 5, 6, 7]:
        r = results["dims"][f"d={d}"]
        print(f"  d={d}: {r['status']} | m={r.get('m_orbits')} | max_clq_hi={r.get('max_clq_hi_float', r.get('best_max_clq')):.6f}", flush=True)


if __name__ == "__main__":
    main()
