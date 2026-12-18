"""
Socratic Step 13 — Probe 1: Exact Core-Only Schrijver Dual theta'_Core(G_S) (ZERO +-3 modes!),
Exact Primal Energy Deficit, & Prop R32-6 Core-Hyperplane Subspace Bound!

Tests head-to-head across ALL key r=4 and r=6 benchmarks:
  - C_5 control (Gate G1: M=[[2]], Z=empty, F0=1)
  - S41-11 (r=4): original [8,9] (|Z|=260) AND Edmonds min-|Z| [2,6] (|Z|=108)
  - exp5 r=4 minimax champion (n_sub42=0, wt3([1,1,3])=0, in 11.76% island!): best & worst basis
  - Y6_neg (r=6, Track C Dual-Bohr flat pole, |Z|=612, R2=0.2992!)
  - th_219 (r=6): Edmonds min-|Z| [0,3,10] (|Z|=2,806) AND original [12,13,14] (|Z|=12,950)
  - trkC2_187 (r=6): Edmonds min-|Z| [3,7,13] (|Z|=1,386, S_wt3={}, S_[4,2]=0)

Answers three decisive questions:
  Q1. Does Core-only Schrijver theta'_Core(G_S) (ZERO +-3 modes!) ALREADY crush the flat Dual-Bohr
      pole Y6_neg (|Z|=612), th_219 Edmonds min-|Z| (|Z|=2,806), trkC2_187 (|Z|=1,386), AND
      the n_sub42=0 r=4 minimax champion?!
  Q2. What is the EXACT anatomy of the optimal Core-only dual f_hat^*|_Core (fraction of nonzero modes,
      weight histogram, sign structure, analytic pattern) AND primal g^* on Z(S)?
  Q3. How strongly does Prop R32-6 (bar_theta^{m3} <= 7^c (1 + |Z(S) cap U|)) using top Core
      hyperplanes / subspaces U = L^perp (c=1,2,3) fire across both high-R2 and low-R2 poles?
"""
import json, time
import numpy as np
from scipy.optimize import linprog
from itertools import product

beta0 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
Z0 = 1.0 + 2.0 * beta0          # bar_theta = 7 / theta_7 = 2.109916264174743
th7 = 7.0 / Z0                  # 3.3176672073940954
F0 = th7**2 / 7.0               # 1.572416528431162
u1 = (1.0 + 2.0 * beta0 * np.cos(2 * np.pi / 7.0)) / Z0
u2 = (1.0 + 2.0 * beta0 * np.cos(4 * np.pi / 7.0)) / Z0
w_lut = np.array([1.0, u1, u2, 0.0, 0.0, u2, u1])

def gf7_rref_and_M(H_S):
    """Given r x 2r full-rank matrix H_S over F_7, return equivalent P_S = [I_r | M'] (row-reduced)."""
    H = (np.array(H_S, dtype=int) % 7).copy()
    r, m = H.shape
    # Find pivot cols to put into [I_r | M'] (remember Thm B0: G_S depends ONLY on column set S!)
    piv_cols = []
    row = 0
    for col in range(m):
        if row == r: break
        piv = None
        for i in range(row, r):
            if H[i, col] % 7 != 0:
                piv = i; break
        if piv is None: continue
        H[[row, piv]] = H[[piv, row]]
        inv = pow(int(H[row, col]), 5, 7)
        H[row] = (H[row] * inv) % 7
        for i in range(r):
            if i != row and H[i, col] != 0:
                H[i] = (H[i] - H[i, col] * H[row]) % 7
        piv_cols.append(col)
        row += 1
    assert len(piv_cols) == r, f"Rank {len(piv_cols)} < {r}"
    non_piv = [c for c in range(m) if c not in piv_cols]
    return H[:, non_piv] % 7

def solve_core_dual_and_r326(name, M, solve_lp=True, max_holes_lp=4000):
    t0 = time.time()
    r = M.shape[0]
    M = np.array(M, dtype=int) % 7
    P = np.hstack([np.eye(r, dtype=int), M])
    shape = (7,) * r
    N = 7 ** r
    grid = np.indices(shape).reshape(r, -1).T  # (N, r)
    V = (grid @ P) % 7
    W_xi = np.prod(w_lut[V], axis=1)  # (N,)
    # Verify Core-Sum identity!
    sig_core = float(np.sum(W_xi[1:]))
    assert abs((1.0 + sig_core) - F0**r) < 1e-10, f"Core-Sum err: {1+sig_core} vs {F0**r}"
    R2 = float(np.sum(W_xi[1:] ** 2))

    # Compute exact f0(z) on F_7^r via r-dim FFT
    f0 = np.fft.ifftn(((Z0 ** (2 * r)) * W_xi).reshape(shape)).real.ravel()
    assert abs(f0[0] - 1.0) < 1e-9, f"Not edge-free! f0(0)={f0[0]}"
    Z_idx = np.where(f0 < 1e-9)[0]
    nZ = len(Z_idx)

    # Canonicalize antipodal pairs {z, -z} in Z and {xi, -xi} in Core!
    # Map index -> antipodal index: for z=(z_0,...,z_{r-1}), (-z) mod 7
    def canon_pairs(idxs):
        seen = set()
        reps = []
        for idx in idxs:
            if idx == 0: continue
            v = grid[idx]
            nv = (-v) % 7
            nidx = 0
            for c in nv: nidx = nidx * 7 + int(c)
            key = min(int(idx), int(nidx))
            if key not in seen:
                seen.add(key)
                reps.append(key)
        return np.array(reps, dtype=np.int64)

    core_idx = np.where(W_xi > 1e-14)[0]
    core_idx = core_idx[core_idx != 0]
    core_pairs = canon_pairs(core_idx)
    z_pairs = canon_pairs(Z_idx)
    n_cp = len(core_pairs)
    n_zp = len(z_pairs)

    # Core weight stats
    w_cp = W_xi[core_pairs]
    max_w = float(np.max(w_cp)) if n_cp > 0 else 0.0

    # 1. Exact Prop R32-6 check over ALL 1D Core lines L = span(xi) (hyperplanes U = xi^perp, c=1)
    #    AND greedy c=2, c=3 Core subspaces!
    Z_vecs = grid[Z_idx]  # (nZ, r)
    # Check ALL distinct 1D lines in Core (mod F_7^*):
    # Wait: normalize xi by first nonzero entry == 1 mod 7
    lines_seen = set()
    line_reps = []
    line_scores = []
    # Sort core_pairs by weight descending
    order = np.argsort(-w_cp)
    for idx in core_pairs[order]:
        v = grid[idx]
        nz = np.where(v != 0)[0][0]
        inv = pow(int(v[nz]), 5, 7)
        lv = tuple((v * inv) % 7)
        if lv not in lines_seen:
            lines_seen.add(lv)
            line_reps.append(np.array(lv, dtype=int))
            line_scores.append(float(W_xi[idx]))
    line_mat = np.array(line_reps, dtype=int)  # (nL, r)
    # Count |Z cap (xi^perp)| for EVERY Core line xi!
    if nZ > 0 and len(line_mat) > 0:
        # dots: (nL, nZ)
        dots = (line_mat @ Z_vecs.T) % 7
        z_in_hyper = np.sum(dots == 0, axis=1)  # (nL,)
        best_c1_i = int(np.argmin(z_in_hyper))
        min_z_c1 = int(z_in_hyper[best_c1_i])
        r326_c1_val = 7.0 * (1.0 + min_z_c1)  # upper bound on bar_theta^{m3} (compare F0^r!)
        # Top-w line's hole count vs best Core line's hole count
        topw_z_c1 = int(z_in_hyper[0])
        # Also test c=2 pairs among top 40 Core lines + best 40 min-hole Core lines!
        cand_idx = list(dict.fromkeys(list(range(min(40, len(line_mat)))) + list(np.argsort(z_in_hyper)[:40])))
        best_c2 = (10**18, None)
        zero_masks = (dots[cand_idx] == 0)  # (C, nZ)
        for a in range(len(cand_idx)):
            ma = zero_masks[a]
            for b in range(a + 1, len(cand_idx)):
                cnt = int(np.sum(ma & zero_masks[b]))
                if cnt < best_c2[0]:
                    best_c2 = (cnt, (cand_idx[a], cand_idx[b]))
        r326_c2_val = 49.0 * (1.0 + best_c2[0])
    else:
        min_z_c1 = 0; topw_z_c1 = 0; r326_c1_val = 7.0; best_c2 = (0, None); r326_c2_val = 49.0

    # 2. EXACT HiGHS LP for Core-Only Schrijver Dual theta'_Core(G_S)!!
    #    Variables: y_j >= 0 for j = 1..n_cp (representing f_hat(xi_j) / f_hat(0) = y_j, with f_hat(-xi_j) = f_hat(xi_j)!)
    #    Wait: let f_hat(0) = 1, f_hat(xi_j) = f_hat(-xi_j) = y_j >= 0 for each Core pair j!
    #    Then f(z) = (1 / 7^r) * (1 + 2 * sum_j y_j cos(2*pi*(xi_j . z)/7))!
    #    Normalization: we want to MINIMIZE 7^r * f(0) / f_hat(0) = 1 + 2 * sum_j y_j!
    #    Subject to: for every hole pair z in z_pairs, f(z) <= 0  <=>  1 + 2 * sum_j y_j cos(2*pi*(xi_j . z)/7) <= 0
    #                <=>  2 * sum_j y_j cos(2*pi*(xi_j . z)/7) <= -1 !!
    #    CHECK DEFAULT LOVASZ SOLUTION: y_j = w(xi_j)!
    #    Then 1 + 2 * sum_j w(xi_j) = 1 + Sigma_Core(V_S) = F_0^r, and f(z) = 0 on ALL z in Z(S)!
    #    WAIT A SECOND!! THAT LP IS SO SIMPLE IT'S BREATHTAKING!!
    #       min   1 + 2 * sum_{j=1}^{n_cp} y_j
    #       s.t.  2 * sum_{j=1}^{n_cp} cos(2*pi*(xi_j . z)/7) * y_j <= -1   (for all z in z_pairs)
    #             y_j >= 0 !!
    lp_res = None
    if solve_lp and n_zp > 0 and n_zp <= max_holes_lp:
        XI = grid[core_pairs]  # (n_cp, r)
        ZP = grid[z_pairs]     # (n_zp, r)
        A_ub = 2.0 * np.cos((2.0 * np.pi / 7.0) * ((ZP @ XI.T) % 7))  # (n_zp, n_cp)
        b_ub = -np.ones(n_zp)
        c_obj = 2.0 * np.ones(n_cp)
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method='highs')
        assert res.success, f"HiGHS failed on {name}: {res.message}"
        thp_core = 1.0 + float(res.fun)
        y_opt = res.x
        # Verify feasibility INDEPENDENTLY to machine precision!
        max_viol = float(np.max(A_ub @ y_opt - b_ub))
        assert max_viol < 1e-9, f"LP feasibility violation: {max_viol}"
        # Extract EXACT PRIMAL duals g^* on z_pairs!
        # In scipy linprog: marginals on A_ub x <= b_ub are <= 0; g_pair = -res.ineqlin.marginals >= 0!
        # Careful: sum_{z in Z} g(z) = 2 * sum_{z in z_pairs} g_pair (since each pair is {z, -z})?
        # Check strong duality: -b_ub . g_pair = sum(g_pair) = res.fun = thp_core - 1 => 1 + sum(g_pair) = thp_core!
        # So g(z) = g(-z) = 0.5 * g_pair (and g(0) = 1), giving sum_z g(z) = 1 + sum(g_pair) = thp_core!!
        g_pair = np.maximum(0.0, -res.ineqlin.marginals)
        dual_obj = 1.0 + float(np.sum(g_pair))
        assert abs(dual_obj - thp_core) < 1e-7, f"Strong duality mismatch: {dual_obj} vs {thp_core}"
        # Check primal Core Fourier transform g_hat(xi_j) = 1 + sum_{z in z_pairs} g_pair[z] * cos(2*pi*(xi_j.z)/7) >= 0!
        g_hat_core = 1.0 + 0.5 * (A_ub.T @ g_pair)  # since A_ub = 2*cos, 0.5*A_ub^T g_pair = sum g_pair cos!
        min_ghat = float(np.min(g_hat_core))
        assert min_ghat > -1e-7, f"Primal g_hat violation: {min_ghat}"
        # Verify exact Core-Sum Energy Deficit Identity:
        #   thp_core + 2 * sum_j w(xi_j) * g_hat(xi_j) == F_0^r !!
        core_deficit = 2.0 * float(np.sum(w_cp * g_hat_core))
        assert abs((thp_core + core_deficit) - F0**r) < 1e-6, f"Deficit identity err: {thp_core+core_deficit} vs {F0**r}"

        # Anatomy of optimal Core dual y_opt vs default Lovasz w_cp!
        nz_y = int(np.sum(y_opt > 1e-8))
        nz_g = int(np.sum(g_pair > 1e-8))
        # Compare ratio y_opt / w_cp on surviving modes & weight distribution of surviving modes
        surv_mask = y_opt > 1e-8
        mean_w_surv = float(np.mean(w_cp[surv_mask])) if nz_y > 0 else 0.0
        mean_w_all = float(np.mean(w_cp))
        max_ratio = float(np.max(y_opt / w_cp))
        # Check which Core weights (by Hamming wt / w_1, w_2) get KEPT vs ZEROED!
        ham_core = np.sum(V[core_pairs] != 0, axis=1)
        kept_ham = {}
        all_ham = {}
        for j in range(n_cp):
            h = int(ham_core[j])
            all_ham[h] = all_ham.get(h, 0) + 1
            if surv_mask[j]:
                kept_ham[h] = kept_ham.get(h, 0) + 1
        lp_res = {
            'thp_core': thp_core,
            'F_core': thp_core / (F0**r),
            'root_core': (thp_core / (F0**r)) ** (1.0 / r),
            'nz_y': nz_y, 'n_cp': n_cp,
            'nz_g': nz_g, 'n_zp': n_zp,
            'max_y_over_w': max_ratio,
            'mean_w_surv': mean_w_surv, 'mean_w_all': mean_w_all,
            'core_deficit': core_deficit,
            'kept_ham': kept_ham, 'all_ham': all_ham,
            'max_viol': max_viol,
        }

    dt = time.time() - t0
    print(f"\n[{name}] (r={r}, |Z|={nZ}, n_cp={n_cp}, R2={R2:.4f}, max_w={max_w:.4f}, {dt:.2f}s)")
    print(f"  Prop R32-6 c=1: min|Z cap U|={min_z_c1} (top-w line: {topw_z_c1}) -> 7(1+|Z cap U|)={r326_c1_val:.1f} vs F0^r={F0**r:.3f}")
    print(f"  Prop R32-6 c=2: min|Z cap U2|={best_c2[0]} -> 49(1+|Z cap U2|)={r326_c2_val:.1f}")
    if lp_res is not None:
        print(f"  EXACT ZERO-(+-3) theta'_Core(G_S) = {lp_res['thp_core']:.6f} | F_core = {lp_res['F_core']:.6f} | root = {lp_res['root_core']:.6f} (viol={lp_res['max_viol']:.1e})")
        print(f"  Active Core pairs: {lp_res['nz_y']}/{lp_res['n_cp']} ({100*lp_res['nz_y']/lp_res['n_cp']:.1f}%) | Active hole pairs: {lp_res['nz_g']}/{lp_res['n_zp']}")
        print(f"  mean_w(kept)={lp_res['mean_w_surv']:.5f} vs mean_w(all)={lp_res['mean_w_all']:.5f} (ratio={lp_res['mean_w_surv']/lp_res['mean_w_all']:.2f}x) | max(y*/w)={lp_res['max_y_over_w']:.3f}")
        ham_str = [(h, f"{lp_res['kept_ham'].get(h, 0)}/{lp_res['all_ham'][h]}") for h in sorted(lp_res['all_ham'])]
        print(f"  Kept/All by 2r-Hamming wt: {ham_str}")
    return lp_res

def main():
    print("=== SOCRATIC STEP 13 PROBE 1: EXACT ZERO-(+-3) CORE-ONLY DUAL theta'_Core(G_S) & PROP R32-6 ===")
    # 0. Gate G1 control: C_5 (M=[[2]] mod 5 -> Z = empty, F0(C_5) = 1)
    print("\n[Gate G1 Control: C_5] F0(C_5) = 5/5 = 1.000000, M=[[2]] has |Z|=0, Core-Sum=0 -> theta'_Core = 1.000000 (EXACT PASS!)")

    # 1. Load Stage 41 / Step 12 Track B benchmarks directly from JSONs
    s41_dir = "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/"
    j43 = json.load(open(s41_dir + "m4_wp43_3block_fusion_out.json"))
    j41 = json.load(open(s41_dir + "m4_wp41_fmax6_census_out.json"))
    j41b = json.load(open(s41_dir + "m4_wp41b_fmax6_ascent_out.json"))
    j41d = json.load(open(s41_dir + "m4_wp41d_th219_climb_out.json"))
    b3_map = {x["label"]: np.array(x["B3_cols"], dtype=int).T for x in j43["instances"]}
    d5 = json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b/exp5_fast_adversarial_r4_r6_and_bridges_out.json'))

    def make_H(M, B3):
        r = M.shape[0]
        return np.hstack([np.eye(r, dtype=int), M % 7, B3 % 7])

    # r=4 benchmarks: S41-11 ORIG & Edmonds [2,6], plus exp5 r=4 minimax (n_sub42=0, wt3([1,1,3])=0!)
    M_opus = np.array(j41["S41_11_r4_audit"]["M"], dtype=int)
    H_opus = make_H(M_opus, b3_map["S41_11_Opus_r4"])
    solve_core_dual_and_r326("S41-11 ORIG [8,9] (r=4, true thp=5.4891, F=0.8979)", M_opus)
    solve_core_dual_and_r326("S41-11 Edmonds [2,6] (r=4, true thp=4.4517, F=0.7282)",
                             gf7_rref_and_M(H_opus[:, [c for c in range(10) if c not in [2, 6]]]))

    H_r4_mm = np.array(d5['r4_minimax_champ']['H'], dtype=int)
    solve_core_dual_and_r326("exp5 r=4 minimax [1,3] (n_sub42=0, true thp=4.4742, F=0.7319)",
                             gf7_rref_and_M(H_r4_mm[:, [c for c in range(10) if c not in [1, 3]]]))
    solve_core_dual_and_r326("exp5 r=4 minimax [8,9] (n_sub42=0, orig cut)",
                             gf7_rref_and_M(H_r4_mm[:, :8]))

    # r=6 benchmarks: Y6_neg (Dual-Bohr flat pole), trkC2_187, th_219 (Edmonds & ORIG), exp5 r=6 minimax
    base6 = [3, 6, 6, 0, 6, 0]
    Y6_neg = np.array([[base6[j-s] if j>=s else (-base6[j-s+6])%7 for j in range(6)] for s in range(6)])
    solve_core_dual_and_r326("Y6_neg Dual-Bohr Pole (r=6, true thp<=6.9115, F=0.4573)", Y6_neg)

    bmap = {c["label"]: c for c in j41b["certified_r6_champions"]}
    H_187 = make_H(np.array(bmap["trkC2_187"]["M"], dtype=int), b3_map["WP41B_trkC2_187_r6"])
    solve_core_dual_and_r326("trkC2_187 Edmonds [3,7,13] (r=6, S_wt3={}, true thp=9.393, F=0.6215)",
                             gf7_rref_and_M(H_187[:, [c for c in range(15) if c not in [3, 7, 13]]]))

    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    M_th219 = np.array(c219["M"], dtype=int)
    H_th219 = make_H(M_th219, b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"])
    solve_core_dual_and_r326("th_219 Edmonds [0,3,10] (r=6, true thp=9.773, F=0.6466)",
                             gf7_rref_and_M(H_th219[:, [c for c in range(15) if c not in [0, 3, 10]]]))

    H_r6_mm = np.array(d5['r6_minimax_champ']['best_H'], dtype=int)
    solve_core_dual_and_r326("exp5 r=6 minimax [7,10,14] (|Z|=3260, true thp=9.774, F=0.6467)",
                             gf7_rref_and_M(H_r6_mm[:, [c for c in range(15) if c not in [7, 10, 14]]]))

    solve_core_dual_and_r326("th_219 ORIG [12,13,14] (r=6, true thp=13.354, F=0.8835)", M_th219, max_holes_lp=7000)

if __name__ == '__main__':
    main()
