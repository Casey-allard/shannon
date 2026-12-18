"""
Socratic Step 13 — Probe 3:
  (A) Exact Bounded-Core L1 Test: L1*(S) = min_{mu in P(Z)} sum_{Core} w(xi) |mu_hat(xi)|
      vs unbounded theta'_Core(G_S) across r = 2, 4, 6 (binary test: does 0 <= y <= w decay exponentially?).
  (B) Exact Algebraic Anatomy of Active Holes supp(g*) & Active Core Modes supp(y*)
      (F_7-rank, subgroup/coset structure, exact reason S41-11 [2,6] has 4 active pairs & th_219 [0,3,10] has 38!).
  (C) DenseV r = 8 (5.76M v!) & Y8_neg: Prop R32-6 Core-subspace hole-killing (c=1,2,3)
      AND Core-only cutting-plane LP for theta'_Core(G_S) on DenseV_MH5_Bbad_r8_s1 Edmonds [13,14]!
"""
import json, time
import numpy as np
from scipy.optimize import linprog

beta0 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
Z0 = 1.0 + 2.0 * beta0
th7 = 7.0 / Z0
F0 = th7**2 / 7.0
u1 = (1.0 + 2.0 * beta0 * np.cos(2 * np.pi / 7.0)) / Z0
u2 = (1.0 + 2.0 * beta0 * np.cos(4 * np.pi / 7.0)) / Z0
w_lut = np.array([1.0, u1, u2, 0.0, 0.0, u2, u1])

def gf7_rank(A):
    M = (np.array(A, dtype=int) % 7).copy()
    if M.size == 0: return 0
    r, c = M.shape
    rk = 0
    for col in range(c):
        if rk == r: break
        piv = None
        for i in range(rk, r):
            if M[i, col] != 0: piv = i; break
        if piv is None: continue
        M[[rk, piv]] = M[[piv, rk]]
        inv = pow(int(M[rk, col]), 5, 7)
        M[rk] = (M[rk] * inv) % 7
        for i in range(r):
            if i != rk and M[i, col] != 0:
                M[i] = (M[i] - M[i, col] * M[rk]) % 7
        rk += 1
    return rk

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

def test_l1_and_anatomy(name, M):
    r = M.shape[0]
    M = np.array(M, dtype=int) % 7
    P = np.hstack([np.eye(r, dtype=int), M])
    shape = (7,) * r
    grid = np.indices(shape).reshape(r, -1).T
    V = (grid @ P) % 7
    W_xi = np.prod(w_lut[V], axis=1)
    f0 = np.fft.ifftn(((Z0 ** (2 * r)) * W_xi).reshape(shape)).real.ravel()
    Z_idx = np.where(f0 < 1e-9)[0]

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

    core_idx = np.where(W_xi > 1e-14)[0]
    core_idx = core_idx[core_idx != 0]
    core_pairs = canon_pairs(core_idx)
    z_pairs = canon_pairs(Z_idx)
    n_cp, n_zp = len(core_pairs), len(z_pairs)
    w_cp = W_xi[core_pairs]
    XI = grid[core_pairs]
    ZP = grid[z_pairs]
    C = np.cos((2.0 * np.pi / 7.0) * ((ZP @ XI.T) % 7))  # (n_zp, n_cp)

    # 1. EXACT BOUNDED-CORE L1 LP:
    #    L1*(S) = max_{s_j in [-1, 1]} min_{z in z_pairs} 2 * sum_j s_j * w_j * C[z, j]
    #    Let x_j = (1 - s_j) / 2 in [0, 1], so s_j = 1 - 2 x_j, and
    #      2 * sum_j s_j w_j C[z, j] = -1 - 4 * sum_j x_j w_j C[z, j]  (since 2 * sum w_j C[z,j] == -1!)
    #    Maximize t s.t. -1 - 4 * sum_j x_j w_j C[z, j] >= t  <=>  4 * sum_j (w_j C[z, j]) x_j + t <= -1, x_j in [0, 1]!
    #    Also check K-capped Core dual: 0 <= y_j <= K * w_j for K = 1, 2, 4, 10, inf!
    A_l1 = np.hstack([4.0 * (C * w_cp[None, :]), np.ones((n_zp, 1))])
    b_l1 = -np.ones(n_zp)
    c_l1 = np.zeros(n_cp + 1); c_l1[-1] = -1.0  # maximize t
    bnds_l1 = [(0.0, 1.0)] * n_cp + [(None, None)]
    res_l1 = linprog(c_l1, A_ub=A_l1, b_ub=b_l1, bounds=bnds_l1, method='highs')
    assert res_l1.success
    L1_star = float(-res_l1.fun)
    l1_ub = 1.0 + (F0**r - 1.0) / (0.5 * (1.0 + L1_star))

    # Also test K-capped Core dual: min 1 + 2 sum y_j s.t. 2 C y <= -1, 0 <= y_j <= K * w_j!
    caps = {}
    for K in [1.0, 2.0, 4.0, 10.0, None]:
        bnds = [(0.0, None if K is None else K * float(w_cp[j])) for j in range(n_cp)]
        rk = linprog(2.0 * np.ones(n_cp), A_ub=2.0 * C, b_ub=-np.ones(n_zp), bounds=bnds, method='highs')
        if rk.success:
            val = 1.0 + float(rk.fun)
            caps[str(K)] = (val, val / (F0**r))
            if K is None:
                y_opt = rk.x
                g_pair = np.maximum(0.0, -rk.ineqlin.marginals)
        else:
            caps[str(K)] = (float('nan'), float('nan'))

    # 2. Anatomy of active holes & active Core modes
    act_z = ZP[g_pair > 1e-7]
    rk_z = gf7_rank(act_z)
    # Check if active holes lie in a small coset or have special distances in F_7^r / special dual dot products
    act_y_idx = np.where(y_opt > 1e-8)[0]
    rk_y = gf7_rank(XI[act_y_idx])
    # Check how many active holes lie in the SAME hyperplanes / subspaces
    # Check max |{z in act_z : z . xi = 0}| over top active Core modes
    # Also check exact weights g_pair on act_z: are they uniform or structured?
    g_nz = np.sort(g_pair[g_pair > 1e-7])[::-1]

    print(f"\n[{name}] (r={r}, |Z|={len(Z_idx)}, F0^r={F0**r:.5f})")
    print(f"  EXACT Bounded-Core L1*(S) = {L1_star:.6f} -> L1 UB = {l1_ub:.6f} (F={l1_ub/F0**r:.5f}, root={(l1_ub/F0**r)**(1/r):.5f})")
    cap_str = " | ".join([f"K={k}: F={v[1]:.5f} (rt={v[1]**(1/r):.4f})" for k, v in caps.items()])
    print(f"  K-capped y<=K*w: {cap_str}")
    print(f"  Active holes: {len(act_z)} pairs, F_7-rank={rk_z}/{r} | top g_pair={np.round(g_nz[:6], 4).tolist()}")
    print(f"  Active Core:  {len(act_y_idx)} pairs, F_7-rank={rk_y}/{r}")

def test_densev_r8():
    print("\n" + "="*80)
    print("PART C: DenseV r=8 (5.76M v!) — Prop R32-6 Core-Subspaces & Core-Only Cutting-Plane LP")
    print("="*80)
    # Reconstruct DenseV_MH5_Bbad_r8_s1 & DenseV_th219fam_r8_s1 from exp2b_densev_r8_to_r22.py!
    import sys
    sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b')
    d2b = json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b/exp2b_densev_r8_to_r22_out.json'))['results']
    # Inspect how matrices are stored in exp2b or build Y8_neg directly!
    # First test Y8_neg = negacyc(3,-1,-1,0,-1,0,0,0)? Check edge-free negacyclic 8x8 first!
    # Also check if M is in d2b!
    print("  exp2b keys for r=8:", [(x['label'], list(x.keys())) for x in d2b if x['r'] == 8])

def main():
    s41_dir = "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/"
    j43 = json.load(open(s41_dir + "m4_wp43_3block_fusion_out.json"))
    j41 = json.load(open(s41_dir + "m4_wp41_fmax6_census_out.json"))
    j41b = json.load(open(s41_dir + "m4_wp41b_fmax6_ascent_out.json"))
    j41d = json.load(open(s41_dir + "m4_wp41d_th219_climb_out.json"))
    b3_map = {x["label"]: np.array(x["B3_cols"], dtype=int).T for x in j43["instances"]}
    d5 = json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b/exp5_fast_adversarial_r4_r6_and_bridges_out.json'))
    def make_H(M, B3):
        return np.hstack([np.eye(M.shape[0], dtype=int), M % 7, B3 % 7])

    # r = 2 baseline: M_H5
    M_H5 = np.array([[2, 5], [2, 3]], dtype=int)
    test_l1_and_anatomy("M_H5 baseline (r=2)", M_H5)

    # r = 4
    M_opus = np.array(j41["S41_11_r4_audit"]["M"], dtype=int)
    H_opus = make_H(M_opus, b3_map["S41_11_Opus_r4"])
    test_l1_and_anatomy("S41-11 ORIG [8,9] (r=4)", M_opus)
    test_l1_and_anatomy("S41-11 Edmonds [2,6] (r=4)", gf7_rref_and_M(H_opus[:, [c for c in range(10) if c not in [2, 6]]]))
    H_r4_mm = np.array(d5['r4_minimax_champ']['H'], dtype=int)
    test_l1_and_anatomy("exp5 r=4 minimax [1,3] (n_sub42=0)", gf7_rref_and_M(H_r4_mm[:, [c for c in range(10) if c not in [1, 3]]]))

    # r = 6
    base6 = [3, 6, 6, 0, 6, 0]
    Y6_neg = np.array([[base6[j-s] if j>=s else (-base6[j-s+6])%7 for j in range(6)] for s in range(6)])
    test_l1_and_anatomy("Y6_neg Dual-Bohr Pole (r=6)", Y6_neg)

    bmap = {c["label"]: c for c in j41b["certified_r6_champions"]}
    H_187 = make_H(np.array(bmap["trkC2_187"]["M"], dtype=int), b3_map["WP41B_trkC2_187_r6"])
    test_l1_and_anatomy("trkC2_187 Edmonds [3,7,13] (r=6)", gf7_rref_and_M(H_187[:, [c for c in range(15) if c not in [3, 7, 13]]]))

    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    H_th219 = make_H(np.array(c219["M"], dtype=int), b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"])
    test_l1_and_anatomy("th_219 Edmonds [0,3,10] (r=6)", gf7_rref_and_M(H_th219[:, [c for c in range(15) if c not in [0, 3, 10]]]))

    H_r6_mm = np.array(d5['r6_minimax_champ']['best_H'], dtype=int)
    test_l1_and_anatomy("exp5 r=6 minimax [7,10,14] (r=6)", gf7_rref_and_M(H_r6_mm[:, [c for c in range(15) if c not in [7, 10, 14]]]))

    test_densev_r8()

if __name__ == '__main__':
    main()
