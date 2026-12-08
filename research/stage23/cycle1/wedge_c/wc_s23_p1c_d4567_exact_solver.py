#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 1, Probe 1c (`wc_s23_p1c_d4567_exact_solver.py`)

Compact exact Q(cos pi/7) 3-point `SA_3 + 3-pt 2^d-Cliques + 3-pt MET` solver
for ALL d = 4, 5, 6, 7!

Two ultra-compact S_3 x B_d symmetric ansatze:
  1) 1D-factorized repulsive kernel: K(i,j,k) = lam_i * lam_j * lam_k * (a_i + a_j + a_k)
     or 2D pairwise-damped kernel:
       P_3(0, x, y) = 1[{0,x,y} IS] * U[i, j] * U[j, k] * U[k, i] * (a_i + a_j + a_k)
     where U is a TINY symmetric positive RATIONAL m x m matrix
     (`m = 30, 50, 77, 112` => only `465, 1275, 3003, 6328` rationals!)
     learned via fast multiplicative clique-damping + 3-way Sinkhorn!
  2) Because U[i,j] are PURE RATIONALS, the marginal system `A * a = (theta^d - 2) * q_d`
     is STILL an `m x m` PURE-RATIONAL linear system solved EXACTLY in Q(cos pi/7)!
  3) Positivity = checking ONLY `m` inequalities `a_o > 0` (and `U[i,j] > 0`)!
  4) ALL `m * 7^d` 3-point 2^d-cliques verified with 100% ZERO-FLOAT integer box-sums!
"""
import json
import math
import os
import time
from fractions import Fraction
import numpy as np

from wc_s23_p1_all_d_ge4_p3_certs import (
    CERT_PATH, OUT_DIR, THETA_QC,
    build_orbit_grid_and_T, qc_add, qc_sub, qc_scale, qc_mul, qc_pow, qc_iv, qc_float,
    solve_rational_linear_system,
)


def find_damped_U_and_solve(d, cert_data, c_lo, c_hi, c_f, target_clq=0.96, max_rounds=45):
    t0 = time.time()
    print(f"\n================ SOLVING d = {d} ================", flush=True)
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

    # First check 1D repulsive sweep: K(i,j,k) = (qi qj qk)^gamma (flat/repulsive!)
    print(f"  [d={d}] Quick 1D gamma sweep (pure linear, m={m} params):", flush=True)
    for gamma in [0.0, 0.25, 0.5, 0.75, -0.25, -0.5]:
        g = np.power(q_f, gamma)
        W = g[:, None, None] * g[None, :, None] * g[None, None, :]
        TW = T_f * W
        M = 2.0 * TW.sum(axis=2)
        M[np.arange(m), np.arange(m)] += TW.sum(axis=(1, 2))
        a = np.linalg.solve(M, rhs_f)
        if a.min() <= 0:
            print(f"    gamma={gamma:+.2f}: a_min={a.min():.5f} <= 0", flush=True)
            continue
        P = W * (a[:, None, None] + a[None, :, None] + a[None, None, :])
        mx_all = 0.0
        for i, rep in enumerate(reps):
            diff_grid = np.roll(orb_grid, shift=rep, axis=axes)
            valid = (orb_grid >= 0) & (diff_grid >= 0)
            val = np.zeros(orb_grid.shape, dtype=np.float64)
            val[valid] = P[i, orb_grid[valid], diff_grid[valid]] / q_f[i]
            bs = val
            for ax in range(d):
                bs = bs + np.roll(bs, shift=-1, axis=ax)
            mx = float(bs.max())
            if mx > mx_all:
                mx_all = mx
        print(f"    gamma={gamma:+.2f}: max_clq={mx_all:.6f}, a in [{a.min():.4f},{a.max():.4f}]", flush=True)

    # Now run fast multiplicative clique-damping on symmetric pairwise matrix U[i, j] > 0!
    # Model: P_3(i, j, k) = U[i, j] * U[j, k] * U[k, i] * (lam_i * lam_j * lam_k)
    # Note: we can fold lam_i into U[i, j] <- U[i, j] * sqrt(lam_i * lam_j)!
    # Wait: U[i,j]*U[j,k]*U[k,i] with U_new[i,j] = U[i,j] * sqrt(lam_i * lam_j) gives
    #   U_new[i,j] U_new[j,k] U_new[k,i] = lam_i lam_j lam_k U[i,j] U[j,k] U[k,i]!
    # EXACTLY ONE m x m symmetric positive matrix U[i, j]!
    # Start from Sinkhorn lam!
    lam = np.power(q_f, 2.0 / 3.0)
    for _ in range(60):
        S = np.einsum("ijk,j,k->i", T_f, lam, lam)
        lam *= np.power(rhs_f / (lam * S), 0.35)
    U = np.sqrt(np.outer(lam, lam))  # U[i,j] U[j,k] U[k,i] = lam_i lam_j lam_k!

    # Precompute for each orbit i: diff_grid_i? For d=7, 112 * 823k int16 = 184 MB!
    # Instead compute np.roll on the fly (only 0.4s per full round even at d=7!).
    best_clq = 1e9
    best_U = U.copy()

    # Precompute 2^d neighbor offsets for extracting vertices of hot cliques!
    cube_offsets = np.array(list(np.ndindex((2,) * d)), dtype=np.int32)  # (2^d, d)

    for rd in range(max_rounds):
        # 1. Re-balance U via 3-way Sinkhorn on W[i,j,k] = U[i,j]*U[j,k]*U[k,i]
        # Note: W[i,j,k] with T[i,j,k] -> let's do 25 Sinkhorn steps on lam_s!
        lam_s = np.ones(m, dtype=np.float64)
        # Precompute K_ijk = T_f * U[i,j] * U[j,k] * U[k,i] -> for m=112, 112^3 * 8 = 11 MB! TINY!
        K_sym = U[:, :, None] * U[None, :, :] * U[:, None, :]  # U[i,j] * U[j,k] * U[i,k] (symmetric!)
        TK = T_f * K_sym
        for _ in range(30):
            S = np.einsum("ijk,j,k->i", TK, lam_s, lam_s)
            lam_s *= np.power(rhs_f / (lam_s * S), 0.35)
        # Fold lam_s into U!
        sq = np.sqrt(lam_s)
        U *= np.outer(sq, sq)
        P = U[:, :, None] * U[None, :, :] * U[:, None, :]

        # 2. Scan ALL m * 7^d cliques and accumulate damping on hot cliques!
        max_clq = 0.0
        worst_i = -1
        hot_count = 0
        # Accumulate multiplicative penalty in log space on pairs (i, oy), (i, od), (oy, od)
        log_pen = np.zeros((m, m), dtype=np.float64)
        thresh = max(target_clq, 0.99 * best_clq) if best_clq < 1.05 else target_clq
        # Use fixed threshold slightly below target to push everything smoothly < target_clq!
        cut_thr = target_clq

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
            if mx > cut_thr:
                # Find top violating clique centers (up to 40 per orbit i)
                flat_bs = bs.ravel()
                hot_idx = np.nonzero(flat_bs > cut_thr)[0]
                hot_count += hot_idx.size
                if hot_idx.size > 40:
                    # Pick top 40
                    top_sel = np.argpartition(flat_bs[hot_idx], -40)[-40:]
                    hot_idx = hot_idx[top_sel]
                coords = np.column_stack(np.unravel_index(hot_idx, orb_grid.shape))  # (H, d)
                # Extract all 2^d vertices of these H hot cliques!
                # pts shape: (H, 2^d, d) mod 7
                pts = (coords[:, None, :] + cube_offsets[None, :, :]) % 7
                pts_idx = tuple(pts[..., ax] for ax in range(d))
                oy_mat = orb_grid[pts_idx]       # (H, 2^d)
                od_mat = diff_grid[pts_idx]      # (H, 2^d)
                v_mat = val[pts_idx]             # (H, 2^d)
                excess = (flat_bs[hot_idx] - cut_thr) / flat_bs[hot_idx]  # (H,) > 0
                # Weight each (oy, od) pair proportionally to its contribution v_mat * excess!
                w_mat = (v_mat * excess[:, None])
                m_valid = (oy_mat >= 0) & (od_mat >= 0) & (w_mat > 0)
                if np.any(m_valid):
                    oys = oy_mat[m_valid]
                    ods = od_mat[m_valid]
                    ws = w_mat[m_valid]
                    # Damp (i, oy), (i, od), and (oy, od) symmetrically!
                    np.add.at(log_pen, (i, oys), ws)
                    np.add.at(log_pen, (oys, i), ws)
                    np.add.at(log_pen, (i, ods), ws)
                    np.add.at(log_pen, (ods, i), ws)
                    np.add.at(log_pen, (oys, ods), ws)
                    np.add.at(log_pen, (ods, oys), ws)

        if max_clq < best_clq:
            best_clq = max_clq
            best_U = U.copy()

        if rd % 5 == 0 or max_clq < target_clq:
            print(f"  [d={d} rd={rd:2d}] max_clq={max_clq:.6f} (best={best_clq:.6f}, orb {orbs[worst_i]}), "
                  f"hot_clqs={hot_count:,}, U in [{U.min():.5f},{U.max():.5f}]", flush=True)

        if max_clq <= target_clq:
            break

        # Normalize log_pen to step size eta so max single-round damping is reasonable (~0.15)
        mx_p = float(log_pen.max())
        if mx_p > 0:
            eta = 0.25 if max_clq > 1.02 else 0.12
            U *= np.exp(-eta * (log_pen / mx_p))
            # Prevent U from hitting 0 (keep strictly positive floor relative to median)
            u_floor = 0.02 * float(np.median(U))
            np.maximum(U, u_floor, out=U)

    print(f"  [d={d}] Pairwise damping finished: best_clq={best_clq:.6f} in {time.time()-t0:.2f}s", flush=True)
    if best_clq >= 0.995:
        return {"d": d, "status": "DAMP_INCOMPLETE", "best_clq": best_clq}

    # --- Now round best_U to clean positive rationals & EXACT Q(c) linear solve for `a`! ---
    U_best = 0.5 * (best_U + best_U.T)
    den = 1000
    while True:
        U_num = np.maximum(1, np.rint(U_best * den).astype(np.int64))
        U_num = np.maximum(U_num, U_num.T)  # exact symmetry!
        U_rf = U_num.astype(np.float64) / den
        W_rf = U_rf[:, :, None] * U_rf[None, :, :] * U_rf[:, None, :]
        TW = T_f * W_rf
        M_f = 2.0 * TW.sum(axis=2)
        M_f[np.arange(m), np.arange(m)] += TW.sum(axis=(1, 2))
        a_f = np.linalg.solve(M_f, rhs_f)
        cond = float(np.linalg.cond(M_f))
        if a_f.min() > 0.20 and a_f.max() < 0.50:
            break
        den *= 10
        if den > 10**7:
            break
    print(f"  [d={d}] Rounded U (den={den}): cond(M)={cond:.2f}, a_f in [{a_f.min():.5f},{a_f.max():.5f}]", flush=True)

    # Exact pure-integer matrix A_rat = den^3 * M_rat (pure integers!)
    t_sol = time.time()
    den3 = Fraction(den) ** 3
    A_rat = [[Fraction(0)] * m for _ in range(m)]
    U_list = U_num.tolist()
    T_list = T.tolist()
    for i in range(m):
        Ui = U_list[i]
        Ti = T_list[i]
        diag_acc = 0
        for j in range(m):
            uij = Ui[j]
            Uj = U_list[j]
            Tij = Ti[j]
            s_k = 0
            for k in range(m):
                tv = Tij[k]
                if tv:
                    s_k += tv * Uj[k] * Ui[k]
            if s_k:
                w_ij = uij * s_k
                diag_acc += w_ij
                A_rat[i][j] += Fraction(2 * w_ij)
        A_rat[i][i] += Fraction(diag_acc)

    B_cols = [[rhs_qc[i][comp] * den3 for i in range(m)] for comp in range(3)]
    X_cols = solve_rational_linear_system(A_rat, B_cols)
    a_qc = [(X_cols[0][i], X_cols[1][i], X_cols[2][i]) for i in range(m)]
    print(f"  [d={d}] Exact Q(c) {m}x{m} linear solve finished in {time.time()-t_sol:.2f}s!", flush=True)

    # --- 100% ZERO-FLOAT Q(c) INTERVAL VERIFICATION ---
    # 1. Exact Q(c) marginals (m/m identical)
    for i in range(m):
        acc = (Fraction(0), Fraction(0), Fraction(0))
        for j in range(m):
            if A_rat[i][j] != 0:
                acc = qc_add(acc, qc_scale(a_qc[j], A_rat[i][j]))
        assert acc == qc_scale(rhs_qc[i], den3), f"d={d} marginal mismatch at {i}!"

    # 2. Exact intervals for a_o and q_o
    a_lo, a_hi, q_lo, q_hi = [], [], [], []
    for i in range(m):
        lo, hi = qc_iv(a_qc[i], c_lo, c_hi)
        a_lo.append(lo); a_hi.append(hi)
        qlo, qhi = qc_iv(q_qc[i], c_lo, c_hi)
        q_lo.append(qlo); q_hi.append(qhi)
    min_a_lo = min(a_lo)
    max_a_hi = max(a_hi)
    assert min_a_lo > 0, f"d={d} min_a_lo <= 0!"

    # 3. Exact ZERO-FLOAT integer upper bound for ALL m * 7^d 3-point 2^d-cliques AND pointwise max(P_3/q_x)!
    t_clq = time.time()
    P_SCALE = 10 ** 12
    S_A = 10 ** 9
    S_C = 10 ** 9
    def frac_ceil_mul(fr, scale):
        return (fr.numerator * scale + fr.denominator - 1) // fr.denominator

    A_hi_int = [frac_ceil_mul(a_hi[j], S_A) for j in range(m)]
    inv_q_hi_int = [frac_ceil_mul(Fraction(1) / q_lo[i], S_C) for i in range(m)]
    DEN_TOT = S_C * S_A * (den ** 3)

    global_clq_hi_int = 0
    global_pt_hi_int = 0
    worst_orb_exact = -1
    for i, rep in enumerate(reps):
        ci_P = inv_q_hi_int[i] * P_SCALE
        ai = A_hi_int[i]
        Ui = U_list[i]
        U_mat = np.zeros((m, m), dtype=np.int64)
        for j in range(m):
            uij = Ui[j]
            Uj = U_list[j]
            base_j = ci_P * uij
            aij = ai + A_hi_int[j]
            row = U_mat[j]
            for k in range(m):
                num = base_j * Uj[k] * Ui[k] * (aij + A_hi_int[k])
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
    print(f"        m={m} orbits | U symmetric {m}x{m} pure-int / {den} | marginals: {m}/{m} IDENTICAL in Q(c)", flush=True)
    print(f"        min_a_lo={float(min_a_lo):.6f} > 0 | max(P_3/q_x) <= {float(max_p3_over_q_hi):.6f} < 0.50 (SA_3+MET strict!)", flush=True)
    print(f"        max 2^d-clq across ALL {m * (7**d):,} 3-pt cliques <= {float(max_clq_hi_exact):.9f} < 1.0 (worst orb {orbs[worst_orb_exact]})", flush=True)

    # Store upper triangle of U_num compactly!
    u_tri = [U_list[i][i:] for i in range(m)]
    return {
        "d": d,
        "status": "ZERO_FLOAT_PASS",
        "m_orbits": m,
        "orbits": [list(o) for o in orbs],
        "U_den": den,
        "U_num_upper_tri": u_tri,
        "a_exact_qc": [[str(x[0]), str(x[1]), str(x[2])] for x in a_qc],
        "min_a_lo": float(min_a_lo),
        "max_a_hi": float(max_a_hi),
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
        "ansatz": "P_3(0,x,y) = 1[{0,x,y} IS] * U[orb(x),orb(y)] * U[orb(y),orb(x-y)] * U[orb(x-y),orb(x)] * (a[orb(x)] + a[orb(y)] + a[orb(x-y)])",
        "dims": {},
    }
    # Start with d=4, 5, 6, 7 (tighter target for d=5,6,7 since 2-pt max_clq is 0.98, 0.90, 0.86!)
    targets = {4: 0.992, 5: 0.985, 6: 0.970, 7: 0.960}
    for d in [4, 5, 6, 7]:
        rec = find_damped_U_and_solve(d, cert_data, c_lo, c_hi, c_f, target_clq=targets[d], max_rounds=60)
        results["dims"][f"d={d}"] = rec

    out_path = os.path.join(OUT_DIR, "wc_s23_p3_all_d4567_exact_cert.json")
    with open(out_path, "w") as f:
        json.dump(results, f)
    sz = os.path.getsize(out_path)
    print(f"\n=== SAVED {out_path} ({sz/1024:.1f} KB) in {time.time()-t_all:.2f}s ===", flush=True)
    for d in [4, 5, 6, 7]:
        r = results["dims"][f"d={d}"]
        print(f"  d={d}: {r['status']} | m={r.get('m_orbits')} | max_clq_hi={r.get('max_clq_hi_float', r.get('best_clq')):.6f}", flush=True)


if __name__ == "__main__":
    main()
