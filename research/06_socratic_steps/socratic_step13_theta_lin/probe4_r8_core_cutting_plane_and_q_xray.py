"""
Socratic Step 13 — Probe 4:
  (A) Exact K=1,2,4,8,inf scaling on true M_H5^{oplus t} (|Z|=8 block, t=1,2,3 -> r=2,4,6)
      to test whether K=2 stays exponential on direct sums or requires K=2^t!
  (B) Deep X-ray of K=1 optimal Core-subtraction q*(xi) = w(xi) - y*_{K=1}(xi) on Y6_neg (F=0.7458)
      and S41-11 [2,6] (F=0.8270): bang-bang 0/1 structure, psi*(z) on Z(S) vs S_2(S)!
  (C) FIRST EXACT r=8 (5.76M vertices!) Core-Only Cutting-Plane HiGHS LP Certification (K=1, K=2, K=inf)
      AND Prop R32-6 (c=1,2,3) on:
        1. DenseV_MH5_Bbad_r8_s1 Edmonds [13,14] (|Z|=33,700)
        2. DenseV_th219fam_r8_s1 Edmonds [0,10]  (|Z|=68,100)
        3. Y8_neg (8D flat Dual-Bohr negacyclic frame!)
"""
import json, time, sys
import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b")
import exp2b_densev_r8_to_r22 as exp2b

beta0 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
Z0 = 1.0 + 2.0 * beta0
th7 = 7.0 / Z0
F0 = th7**2 / 7.0
u1 = (1.0 + 2.0 * beta0 * np.cos(2 * np.pi / 7.0)) / Z0
u2 = (1.0 + 2.0 * beta0 * np.cos(4 * np.pi / 7.0)) / Z0
w_lut = np.array([1.0, u1, u2, 0.0, 0.0, u2, u1])

def gf7_rref_and_M(H_S):
    H = (np.array(H_S, dtype=int) % 7).copy()
    r, m = H.shape
    piv_cols = []
    row = 0
    for col in range(m):
        if row == r: break
        piv = None
        for i in range(row, r):
            if H[i, col] % 7 != 0: piv = i; break
        if piv is None: continue
        H[[row, piv]] = H[[piv, row]]
        inv = pow(int(H[row, col]), 5, 7)
        H[row] = (H[row] * inv) % 7
        for i in range(r):
            if i != row and H[i, col] != 0:
                H[i] = (H[i] - H[i, col] * H[row]) % 7
        piv_cols.append(col)
        row += 1
    non_piv = [c for c in range(m) if c not in piv_cols]
    return H[:, non_piv] % 7

M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
B_219_0 = np.array([[2, 4], [1, 4]], dtype=np.int64)
B_219_1 = np.array([[1, 1], [4, 2]], dtype=np.int64)
B_219_2 = np.array([[4, 5], [3, 6]], dtype=np.int64)

def test_block_direct_sums():
    print("=== PART A: TRUE M_H5^{oplus t} (|Z|=8 BLOCK!) K-CAPPED CORE SCALING (t=1,2,3) ===")
    for base_name, Mb in [("M_H5 [[1,1],[2,4]] (|Z|=8)", M_H5), ("B_219_0 [[2,4],[1,4]]", B_219_0)]:
        for t in (1, 2, 3):
            r = 2 * t
            M = np.zeros((r, r), dtype=int)
            for j in range(t):
                M[2*j:2*j+2, 2*j:2*j+2] = Mb
            P = np.hstack([np.eye(r, dtype=int), M])
            shape = (7,) * r
            grid = np.indices(shape).reshape(r, -1).T
            V = (grid @ P) % 7
            W_xi = np.prod(w_lut[V], axis=1)
            f0 = np.fft.ifftn(((Z0 ** (2 * r)) * W_xi).reshape(shape)).real.ravel()
            assert abs(f0[0] - 1.0) < 1e-9
            Z_idx = np.where(f0 < 1e-9)[0]
            # For r=6 (t=3), |Z|=7^6 - 41^3 = 48,728 -> too large for dense LP; only run t=1,2 dense and t=3 if |Z|<=5000
            if len(Z_idx) > 8000:
                print(f"  {base_name} t={t} (r={r}): |Z|={len(Z_idx)} (skipping dense LP; know exact product K=2^t)")
                continue
            def canon_pairs(idxs):
                seen = set(); reps = []
                for idx in idxs:
                    if idx == 0: continue
                    v = grid[idx]; nv = (-v) % 7
                    nidx = 0
                    for c in nv: nidx = nidx * 7 + int(c)
                    key = min(int(idx), int(nidx))
                    if key not in seen:
                        seen.add(key); reps.append(key)
                return np.array(reps, dtype=np.int64)
            core_idx = np.where(W_xi > 1e-14)[0]; core_idx = core_idx[core_idx != 0]
            cp = canon_pairs(core_idx); zp = canon_pairs(Z_idx)
            w_cp = W_xi[cp]
            C = np.cos((2.0 * np.pi / 7.0) * ((grid[zp] @ grid[cp].T) % 7))
            res_str = []
            for K in [1.0, 2.0, 4.0, 8.0, None]:
                bnds = [(0.0, None if K is None else K * float(w_cp[j])) for j in range(len(cp))]
                rk = linprog(2.0 * np.ones(len(cp)), A_ub=2.0 * C, b_ub=-np.ones(len(zp)), bounds=bnds, method='highs')
                val = (1.0 + float(rk.fun)) / (F0**r)
                res_str.append(f"K={K}: F={val:.5f} (rt={val**(1/r):.4f})")
            print(f"  {base_name} t={t} (r={r}, |Z|={len(Z_idx)}, n_cp={len(cp)}): " + " | ".join(res_str))

def xray_k1_q_on_y6():
    print("\n=== PART B: X-RAY OF K=1 OPTIMAL CORE-SUBTRACTION q*(xi) = w(xi) - y*_{K=1}(xi) ON Y6_neg ===")
    base6 = [3, 6, 6, 0, 6, 0]
    M = np.array([[base6[j-s] if j>=s else (-base6[j-s+6])%7 for j in range(6)] for s in range(6)], dtype=int)
    r = 6
    P = np.hstack([np.eye(r, dtype=int), M])
    shape = (7,) * r
    grid = np.indices(shape).reshape(r, -1).T
    V = (grid @ P) % 7
    W_xi = np.prod(w_lut[V], axis=1)
    f0 = np.fft.ifftn(((Z0 ** (2 * r)) * W_xi).reshape(shape)).real.ravel()
    Z_idx = np.where(f0 < 1e-9)[0]
    pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)
    def canon_pairs(idxs):
        v = grid[idxs]
        nv = (-v) % 7
        nidxs = nv @ pows
        keys = np.minimum(idxs, nidxs)
        return np.unique(keys[keys != 0])
    core_idx = np.where(W_xi > 1e-14)[0]
    cp = canon_pairs(core_idx); zp = canon_pairs(Z_idx)
    w_cp = W_xi[cp]
    C = np.cos((2.0 * np.pi / 7.0) * ((grid[zp] @ grid[cp].T) % 7))
    bnds = [(0.0, float(w_cp[j])) for j in range(len(cp))]
    rk = linprog(2.0 * np.ones(len(cp)), A_ub=2.0 * C, b_ub=-np.ones(len(zp)), bounds=bnds, method='highs')
    y1 = rk.x
    q1 = w_cp - y1
    frac_ratio = q1 / w_cp
    n_zero = int(np.sum(frac_ratio < 1e-6))       # kept at full w_j (y=w, q=0)
    n_one = int(np.sum(frac_ratio > 1.0 - 1e-6))  # completely removed (y=0, q=w)
    n_mid = len(cp) - n_zero - n_one
    # Compute spatial psi*(z) = 2 * sum_j q1[j] cos(xi_j . z) across ALL 7^6 points via FFT!
    Q_hat = np.zeros(7**r, dtype=float)
    for j, idx in enumerate(cp):
        v = grid[idx]; nidx = int(((-v) % 7) @ pows)
        Q_hat[idx] = q1[j]; Q_hat[nidx] = q1[j]
    psi = (7**r) * np.fft.ifftn(Q_hat.reshape(shape)).real.ravel()
    # Note: psi(0) = sum Q_hat = 2 * sum q1! Check psi >= 0 on Z_idx!
    min_psi_Z = float(np.min(psi[Z_idx]))
    mean_psi_Z = float(np.mean(psi[Z_idx]))
    max_psi_Z = float(np.max(psi[Z_idx]))
    min_psi_all = float(np.min(psi))
    # Compare psi(z) vs 7^r * f0(z) / Z0^{2r} = 1 + sum w(xi) cos(xi.z)!
    # Notice: 1 + sum y1 cos(xi.z) = (7^r f0(z)/Z0^{2r}) - psi(z) =: f_y(z)
    # Check correlation of q1/w with (-u_hat), with w, and with (w1, w2)!
    u_hat = np.mean(C, axis=0)
    print(f"  Y6_neg K=1: F={(1+rk.fun)/F0**r:.5f} | 2*sum(q1)={2*np.sum(q1):.5f} (out of Sigma_Core={F0**r-1:.5f}, {100*2*np.sum(q1)/(F0**r-1):.1f}% removed!)")
    print(f"  Bang-bang q1/w: {n_one} full-removed (q=w), {n_zero} full-kept (q=0), {n_mid} fractional")
    print(f"  psi*(z) on Z (612 pts): min={min_psi_Z:+.3e}, mean={mean_psi_Z:+.5f}, max={max_psi_Z:+.5f} | psi*(0)={psi[0]:.5f} | min_all={min_psi_all:+.5f}")
    print(f"  Mean w_cp: removed (q=w)={np.mean(w_cp[frac_ratio>0.99]):.5f} vs kept (q=0)={np.mean(w_cp[frac_ratio<0.01]):.5f}")
    print(f"  Mean u_hat (1_Z_hat/|Z|): removed (q=w)={np.mean(u_hat[frac_ratio>0.99]):+.5f} vs kept (q=0)={np.mean(u_hat[frac_ratio<0.01]):+.5f}")
    # Check what percentage of removed modes have u_hat > 0 vs u_hat < 0!
    print(f"  Among removed (q=w): {100*np.mean(u_hat[frac_ratio>0.99] > 0):.1f}% have u_hat > 0; among kept (q=0): {100*np.mean(u_hat[frac_ratio<0.01] < 0):.1f}% have u_hat < 0!")
    # Check spatial locations where psi*(z) < 0: how big is f0(z) there?
    neg_mask = psi < -1e-6
    print(f"  Spatial psi*(z) < 0 on {np.sum(neg_mask)}/{7**r} pts: min(f0) on psi<0 = {np.min(f0[neg_mask]):.5f}, mean(f0)={np.mean(f0[neg_mask]):.5f} vs global mean(f0)={1/F0**r:.5f}")

def solve_r8_core_cutting_plane(name, M, K_list=(1.0, 2.0, None)):
    """EXACT cutting-plane HiGHS LP on 5.76M-vertex r=8 graph using exact 8D FFT violation oracle!"""
    t0 = time.time()
    r = 8
    N = 7 ** r  # 5,764,801
    M = np.array(M, dtype=np.int64) % 7
    shape = (7,) * r
    pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)

    # Compute W_xi across ALL 5.76M points in fast vectorized chunks (low memory!)
    # Actually: grid (5.76M, 8) of int8 takes only 46 MB!
    # Build digits in base 7 fast via reshape/broadcast:
    idx_all = np.arange(N, dtype=np.int64)
    X_int = np.empty((N, r), dtype=np.int8)
    tmp = idx_all.copy()
    for j in range(r - 1, -1, -1):
        X_int[:, j] = tmp % 7
        tmp //= 7
    # V_R = (X @ M) % 7! Notice W(xi) = prod w_lut[X_int] * prod w_lut[(X_int @ M) % 7]!
    # Compute in chunks of 500k to keep peak RAM tiny:
    W_xi = np.zeros(N, dtype=np.float64)
    w_lut_f = w_lut.astype(np.float64)
    M_i8 = M.astype(np.int16)
    for start in range(0, N, 500000):
        end = min(N, start + 500000)
        blk = X_int[start:end].astype(np.int16)
        w1 = np.prod(w_lut_f[blk], axis=1)
        nz = w1 > 0
        if np.any(nz):
            blk_nz = blk[nz]
            mr = (blk_nz @ M_i8) % 7
            w2 = np.prod(w_lut_f[mr], axis=1)
            w_tot = np.zeros(end - start, dtype=np.float64)
            w_tot[nz] = w1[nz] * w2
            W_xi[start:end] = w_tot

    sig_core = float(np.sum(W_xi[1:]))
    assert abs((1.0 + sig_core) - F0**r) < 1e-8, f"r=8 Core-Sum err: {1+sig_core} vs {F0**r}"
    R2 = float(np.sum(W_xi[1:] ** 2))
    # Exact 8D FFT to get f0(z) and ALL exact holes Z!
    f0 = np.fft.ifftn(((Z0 ** (2 * r)) * W_xi).reshape(shape)).real.ravel()
    assert abs(f0[0] - 1.0) < 1e-8, f"r=8 not edge-free! f0(0)={f0[0]}"
    Z_idx = np.where(f0 < 1e-8)[0]
    nZ = len(Z_idx)

    # Canonical antipodal pairs of Core!
    core_idx = np.where(W_xi > 1e-14)[0]
    core_idx = core_idx[core_idx != 0]
    v_c = X_int[core_idx].astype(np.int64)
    n_c = ((-v_c) % 7) @ pows
    cp = np.unique(np.minimum(core_idx, n_c))
    n_cp = len(cp)
    w_cp = W_xi[cp]
    XI = X_int[cp].astype(np.int64)  # (n_cp, 8)
    cp_neg = (((-XI) % 7) @ pows).astype(np.int64)

    # Quick Prop R32-6 check on top-200 highest-weight Core lines (c=1, c=2, c=3)!
    top_ord = np.argsort(-w_cp)[:200]
    lines_seen = set(); line_reps = []
    for j in top_ord:
        v = XI[j]
        nz = np.where(v != 0)[0][0]
        inv = pow(int(v[nz]), 5, 7)
        lv = tuple((v * inv) % 7)
        if lv not in lines_seen:
            lines_seen.add(lv); line_reps.append(np.array(lv, dtype=np.int64))
    line_mat = np.array(line_reps, dtype=np.int64)
    Z_vecs = X_int[Z_idx].astype(np.int64)
    # Compute |Z cap U| for c=1 and greedy c=2, c=3!
    dots = (line_mat @ Z_vecs.T) % 7
    z_c1 = np.sum(dots == 0, axis=1)
    min_c1 = int(np.min(z_c1))
    # Greedy c=2 among top 60 best c=1 lines
    best60 = np.argsort(z_c1)[:60]
    zmasks = (dots[best60] == 0)
    best_c2 = (10**18, 0, 0)
    for a in range(len(best60)):
        for b in range(a + 1, len(best60)):
            cnt = int(np.sum(zmasks[a] & zmasks[b]))
            if cnt < best_c2[0]: best_c2 = (cnt, a, b)
    # Greedy c=3 extending best_c2
    m2 = zmasks[best_c2[1]] & zmasks[best_c2[2]]
    best_c3 = int(np.min([np.sum(m2 & zmasks[c]) for c in range(len(best60)) if c not in (best_c2[1], best_c2[2])]))

    print(f"\n=== [r=8: {name}] (|Z|={nZ}, n_cp={n_cp}, R2={R2:.4f}, max_w={np.max(w_cp):.5f}, setup={time.time()-t0:.1f}s) ===", flush=True)
    print(f"  Prop R32-6 (top Core lines): c=1 min|Z cap U1|={min_c1} (7*={7*(1+min_c1)}) | c=2 min|Z cap U2|={best_c2[0]} (49*={49*(1+best_c2[0])}) | c=3 min|Z cap U3|={best_c3} (343*={343*(1+best_c3)}) [F0^8={F0**8:.3f}]", flush=True)

    # Canonical hole pairs!
    v_z = Z_vecs
    n_z = ((-v_z) % 7) @ pows
    zp_all = np.unique(np.minimum(Z_idx, n_z))
    n_zp = len(zp_all)

    # Exact cutting-plane HiGHS LP!
    rng = np.random.default_rng(42)
    # Start with 250 random hole pairs
    init_sz = min(250, n_zp)
    for K in K_list:
        tk = time.time()
        active_set = set(rng.choice(zp_all, size=init_sz, replace=False).tolist())
        active_list = sorted(active_set)
        bnds = [(0.0, None if K is None else K * float(w_cp[j])) for j in range(n_cp)]
        c_obj = 2.0 * np.ones(n_cp)
        # Prebuild cosine rows incrementally
        ZP_act = X_int[active_list].astype(np.int64)
        A_ub = 2.0 * np.cos((2.0 * np.pi / 7.0) * ((ZP_act @ XI.T) % 7))
        b_ub = -np.ones(len(active_list))
        cert_ub = F0 ** 8
        for rd in range(18):
            res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bnds, method='highs')
            assert res.success, f"HiGHS fail K={K} rd={rd}: {res.message}"
            y_cur = res.x
            lp_val = 1.0 + float(res.fun)
            # EXACT 8D FFT ORACLE across ALL 5.76M points (exact check on ALL nZ holes!)
            Y_hat = np.zeros(N, dtype=np.float64)
            Y_hat[0] = 1.0
            Y_hat[cp] = y_cur
            Y_hat[cp_neg] = y_cur
            # f_unnorm(z) = 1 + 2 sum y_j cos(xi_j . z) = N * ifftn(Y_hat)!
            f_z = N * np.fft.ifftn(Y_hat.reshape(shape)).real.ravel()
            z_vals = f_z[zp_all]  # want <= 0 everywhere!
            max_viol = float(np.max(z_vals))
            # Even before exact convergence, scaling y_cur -> y_cur / (1 - max_viol) if max_viol < 1 gives
            # an IMMEDIATELY CERTIFIED upper bound! Wait: 1 + 2*sum y cos <= max_viol => 2*sum y cos <= -(1 - max_viol)
            if max_viol < 1.0 - 1e-9:
                scale = 1.0 / (1.0 - max(0.0, max_viol))
                c_ub = 1.0 + scale * float(res.fun)
                if c_ub < cert_ub: cert_ub = c_ub
            print(f"    K={str(K):4s} rd={rd:2d} (rows={len(active_list):4d}): lp_lb={lp_val:.5f} (F={lp_val/F0**8:.5f}) | max_viol={max_viol:+.4e} | cert_ub={cert_ub:.5f} (F={cert_ub/F0**8:.5f}, rt={(cert_ub/F0**8)**(1/8):.5f})", flush=True)
            if max_viol < 1e-6:
                break
            # Add top 250 most-violated hole pairs!
            viol_ord = np.argsort(-z_vals)
            new_pts = []
            for idx_p in viol_ord:
                if z_vals[idx_p] <= 1e-7: break
                pt = int(zp_all[idx_p])
                if pt not in active_set:
                    active_set.add(pt)
                    new_pts.append(pt)
                    if len(new_pts) >= 250: break
            if not new_pts: break
            active_list.extend(new_pts)
            ZP_new = X_int[new_pts].astype(np.int64)
            A_new = 2.0 * np.cos((2.0 * np.pi / 7.0) * ((ZP_new @ XI.T) % 7))
            A_ub = np.vstack([A_ub, A_new])
            b_ub = -np.ones(len(active_list))
        print(f"  => [r=8 {name} | K={K}] DONE ({time.time()-tk:.1f}s): cert_ub={cert_ub:.6f} | F={cert_ub/F0**8:.6f} | root={(cert_ub/F0**8)**(1/8):.6f}", flush=True)

def main():
    test_block_direct_sums()
    xray_k1_q_on_y6()

    # Reconstruct exact DenseV r=8 Edmonds cuts from exp2b!
    print("\n=== PART C: RECONSTRUCTING EXACT DenseV r=8 & Y8_neg ===")
    d2b = json.load(open("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b/exp2b_densev_r8_to_r22_out.json"))["results"]
    rec_mh5 = next(x for x in d2b if x["label"] == "DenseV_MH5_Bbad_r8_s1")
    rec_219 = next(x for x in d2b if x["label"] == "DenseV_th219fam_r8_s1")

    # 1. DenseV_MH5_Bbad_r8_s1 (base blocks = M_H5^4, u, v from JSON, B3 from sh.find_structured_holes_and_B3)
    sh_mh5 = exp2b.Rank1BlockShear([M_H5.copy() for _ in range(4)],
                                   np.array(rec_mh5["u"], dtype=np.int64),
                                   np.array(rec_mh5["v"], dtype=np.int64))
    B3_mh5 = sh_mh5.find_structured_holes_and_B3(target_m3=rec_mh5["target_m3_F0_floor"], seed=908)
    H_mh5 = np.hstack([np.eye(8, dtype=np.int64), sh_mh5.M, np.array(B3_mh5, dtype=np.int64).T]) % 7
    I3_mh5 = rec_mh5["r8_fft_edmonds_best"]["I3"]
    M_mh5_ed = gf7_rref_and_M(H_mh5[:, [c for c in range(H_mh5.shape[1]) if c not in I3_mh5]])
    solve_r8_core_cutting_plane(f"DenseV_MH5_Bbad_r8 Edmonds I3={I3_mh5}", M_mh5_ed, K_list=(1.0, 2.0, None))

    # 2. DenseV_th219fam_r8_s1
    cycle_blks = [B_219_0, B_219_1, B_219_2]
    sh_219 = exp2b.Rank1BlockShear([cycle_blks[j % 3].copy() for j in range(4)],
                                   np.array(rec_219["u"], dtype=np.int64),
                                   np.array(rec_219["v"], dtype=np.int64))
    B3_219 = sh_219.find_structured_holes_and_B3(target_m3=rec_219["target_m3_F0_floor"], seed=908)
    H_219 = np.hstack([np.eye(8, dtype=np.int64), sh_219.M, np.array(B3_219, dtype=np.int64).T]) % 7
    I3_219 = rec_219["r8_fft_edmonds_best"]["I3"]
    M_219_ed = gf7_rref_and_M(H_219[:, [c for c in range(H_219.shape[1]) if c not in I3_219]])
    solve_r8_core_cutting_plane(f"DenseV_th219fam_r8 Edmonds I3={I3_219}", M_219_ed, K_list=(1.0, 2.0))

    # 3. Search a clean edge-free 8D negacyclic Dual-Bohr flat frame Y8_neg (first row weight 4-5, |Z| tiny!)
    # Check negacyclic rows with (3, -1, -1, 0, -1, ...) mod 7:
    from itertools import product
    T8 = np.array(list(product((-1, 0, 1), repeat=8)), dtype=np.int8)
    T8_nz = np.delete(T8, (3**8) // 2, axis=0).astype(np.int16)
    Y8_best = None
    for cands in [
        [3, 6, 6, 0, 6, 0, 0, 0],
        [3, 6, 6, 0, 6, 1, 0, 0],
        [3, 6, 6, 1, 0, 6, 0, 0],
        [3, 6, 0, 6, 6, 0, 1, 0],
        [3, 6, 6, 0, 0, 6, 1, 0],
        [3, 6, 1, 6, 0, 6, 0, 0],
        [3, 1, 6, 6, 0, 6, 0, 0],
        [3, 6, 6, 0, 6, 0, 1, 0],
    ]:
        Y8 = np.array([[cands[j-s] if j>=s else (-cands[j-s+8])%7 for j in range(8)] for s in range(8)], dtype=np.int64)
        Mb = (T8_nz @ Y8.T) % 7
        if bool(np.all(np.max(np.minimum(Mb, 7 - Mb), axis=1) >= 2)):
            Y8_best = (cands, Y8)
            break
    if Y8_best is not None:
        solve_r8_core_cutting_plane(f"Y8_neg Dual-Bohr {Y8_best[0]}", Y8_best[1], K_list=(1.0, 2.0))

if __name__ == '__main__':
    main()
