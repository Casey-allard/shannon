"""
Socratic Step 13 — Probe 2: Deep X-Ray of the Exact Core-Only Dual theta'_Core(G_S),
Minimax Game M^{-1} = min_mu max_{Core} (-mu_hat), & Exact PSD Quadratic Bound 1 + 1/(min mu^T F0 mu)!

Checks:
  1. Exact comparison of:
       - F_0^r (Lovasz default)
       - 1 + 1 / (min_{mu in P(Z)} mu^T F_0 mu)  [Exact 1-line PSD Quadratic Bound Theorem 13.1!]
       - 1 + 1 / (max_{Core} (-1_Z_hat / |Z|))   [Uniform-hole 1-line lower bound on M^{-1}!]
       - Exact theta'_Core(G_S)                  [Zero-(+-3) Core-only Schrijver!]
       - Full Schrijver theta'(G_S)
  2. Exact anatomy of the sparse active hole support supp(g*) (e.g. ONLY 4 hole pairs on S41-11 [2,6],
     38 on th_219 [0,3,10], 128 on Y6_neg): is supp(g*) a clique in the hole graph H_Z (i.e. an IS of G_S!),
     or an almost-IS with tiny f_0(z-z') leakage?!
  3. Exact anatomy of optimal Core dual y*(xi): correlation with -1_Z_hat(xi), with w(xi), AND test
     whether simple 1-line analytic Core duals (e.g., thresholded/reweighted by -1_Z_hat(xi)!) beat F_0^r!
"""
import json, time
import numpy as np
from scipy.optimize import linprog, minimize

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
    non_piv = [c for c in range(m) if c not in piv_cols]
    return H[:, non_piv] % 7

def xray_instance(name, M):
    r = M.shape[0]
    M = np.array(M, dtype=int) % 7
    P = np.hstack([np.eye(r, dtype=int), M])
    shape = (7,) * r
    grid = np.indices(shape).reshape(r, -1).T
    V = (grid @ P) % 7
    W_xi = np.prod(w_lut[V], axis=1)
    f0 = np.fft.ifftn(((Z0 ** (2 * r)) * W_xi).reshape(shape)).real.ravel()
    Z_idx = np.where(f0 < 1e-9)[0]
    nZ = len(Z_idx)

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

    # Exact cosine matrix C[a, j] = cos(2*pi*(ZP[a].XI[j])/7)
    C = np.cos((2.0 * np.pi / 7.0) * ((ZP @ XI.T) % 7))  # (n_zp, n_cp)

    # 1. Solve exact Core-only LP
    res = linprog(2.0 * np.ones(n_cp), A_ub=2.0 * C, b_ub=-np.ones(n_zp), bounds=(0, None), method='highs')
    assert res.success
    thp_core = 1.0 + float(res.fun)
    y_opt = res.x
    g_pair = np.maximum(0.0, -res.ineqlin.marginals)
    mu_pair = g_pair / float(np.sum(g_pair))  # probability measure on z_pairs (symmetric on Z!)
    M_opt = thp_core - 1.0

    # Check exact minimax relation: mu_hat(xi_j) = (C.T @ mu_pair)[j]
    mu_hat = C.T @ mu_pair  # (n_cp,)
    max_neg_muhat = float(np.max(-mu_hat))
    assert abs(1.0 + 1.0 / max_neg_muhat - thp_core) < 1e-6

    # Check exact Parseval quadratic value Q_val = mu^T F0 mu on optimal mu_pair!
    # Recall: F0^r * (mu^T F0 mu) = 1 + 2 * sum_j w_cp[j] * mu_hat[j]^2!
    quad_at_mu_opt = (1.0 + 2.0 * float(np.sum(w_cp * (mu_hat ** 2)))) / (F0 ** r)
    # Wait: compute exact min_{mu in P(Z)} mu^T F0 mu!
    # By exact duality, min_{mu in P(Z)} (1 + 2 sum_j w_j (C^T mu)_j^2) / F0^r is a strictly convex QP over the simplex!
    # Even faster: Frank-Wolfe / projected gradient on simplex mu_pair (exact certified lower bound via dual gap!)
    # Notice gradient of J(mu) = 1 + 2 * sum_j w_j (C^T mu)_j^2 is 4 * C @ (w_cp * (C^T mu))!
    # Wait: let's solve min_{mu in Delta} J(mu) by Pairwise Frank-Wolfe to dual gap < 1e-6!
    mu_fw = mu_pair.copy()
    v_fw = C.T @ mu_fw  # (n_cp,)
    J_cur = 1.0 + 2.0 * float(np.sum(w_cp * (v_fw ** 2)))
    best_lb = 0.0
    for it in range(1500):
        grad = 4.0 * (C @ (w_cp * v_fw))  # (n_zp,)
        i_min = int(np.argmin(grad))
        # Dual lower bound: J(mu) + min_i grad_i - mu^T grad
        dgap = float(np.dot(mu_fw, grad) - grad[i_min])
        lb = J_cur - dgap
        if lb > best_lb: best_lb = lb
        if dgap < 1e-7: break
        # Away-step or standard line search toward e_{i_min}:
        d_vec = -mu_fw.copy(); d_vec[i_min] += 1.0
        dv = C[i_min] - v_fw
        # J(mu + t d) = J_cur + 4 t sum(w * v * dv) + 2 t^2 sum(w * dv^2)
        num = -2.0 * float(np.sum(w_cp * v_fw * dv))
        den = 2.0 * float(np.sum(w_cp * (dv ** 2)))
        t_step = min(1.0, max(0.0, num / den)) if den > 1e-18 else 0.0
        mu_fw += t_step * d_vec
        v_fw += t_step * dv
        J_cur = 1.0 + 2.0 * float(np.sum(w_cp * (v_fw ** 2)))
    qp_min_lb = best_lb / (F0 ** r)
    qp_min_ub = J_cur / (F0 ** r)
    # Certified UPPER BOUND on theta'_Core(G_S) from Theorem 13.1: 1 + 1 / qp_min_lb!
    thm13_1_ub = 1.0 + 1.0 / qp_min_lb

    # ALSO test the UNIFORM measure mu_unif on Z: what is mu_unif^T F0 mu_unif and max_Core(-1_Z_hat/|Z|)?
    u_hat = np.mean(C, axis=0)  # = 1_Z_hat(xi_j) / |Z| on Core!
    quad_unif = (1.0 + 2.0 * float(np.sum(w_cp * (u_hat ** 2)))) / (F0 ** r)
    max_neg_uhat = float(np.max(-u_hat))
    frac_neg_uhat = float(np.mean(u_hat < 0))
    # Weighted fraction of Core where u_hat < 0:
    p_w = (2.0 * w_cp) / (F0 ** r - 1.0)
    w_frac_neg_uhat = float(np.sum(p_w[u_hat < 0]))
    w_E_pos_uhat = float(np.sum(p_w * np.maximum(0.0, u_hat)))
    # Check our 2-line exact bound on mu_opt:
    w_frac_neg_mu = float(np.sum(p_w[mu_hat < 0]))
    w_E_pos_mu = float(np.sum(p_w * np.maximum(0.0, mu_hat)))
    # Check active holes graph structure! (Are pairs z, z' in supp(mu_opt) mostly non-edges z-z' in Z?)
    act_z = np.where(g_pair > 1e-7)[0]
    Z_set = set(map(tuple, grid[Z_idx]))
    n_act = len(act_z)
    # Full active set = {+z, -z for z in act_z}: size 2*n_act
    act_pts = []
    for a in act_z:
        v = grid[z_pairs[a]]
        act_pts.append(tuple(v))
        act_pts.append(tuple((-v) % 7))
    # Count edges vs non-edges among act_pts (in G_S, non-edge iff diff in Z_set!)
    tot_pairs = 0; non_edges = 0
    for i in range(len(act_pts)):
        vi = act_pts[i]
        for j in range(i + 1, len(act_pts)):
            vj = act_pts[j]
            diff = tuple((vi[k] - vj[k]) % 7 for k in range(r))
            tot_pairs += 1
            if diff in Z_set:
                non_edges += 1
    nonedge_frac = non_edges / max(1, tot_pairs)

    # Check correlation between optimal dual y_opt > 0 and (-u_hat) (uniform hole cosine!)
    kept = y_opt > 1e-8
    mean_negu_kept = float(np.mean(-u_hat[kept]))
    mean_negu_zero = float(np.mean(-u_hat[~kept]))

    # Check if 1-line ANALYTIC dual y_j = c * w_j * max(0, -u_hat_j)^p beats F_0^r!
    best_an = F0 ** r
    best_an_desc = "none"
    for p_pow in [0.5, 1.0, 2.0, 3.0]:
        y_raw = w_cp * (np.maximum(0.0, -u_hat) ** p_pow)
        if np.sum(y_raw) < 1e-12: continue
        # Need 2 * (C @ y_raw) <= -t => scale by 1 / min_z (-2 * (C @ y_raw)) if ALL holes are strictly negative!
        vals = 2.0 * (C @ y_raw)
        max_v = float(np.max(vals))
        if max_v < -1e-12:
            scale = -1.0 / max_v
            ub = 1.0 + 2.0 * scale * float(np.sum(y_raw))
            if ub < best_an:
                best_an = ub; best_an_desc = f"w*(-u_hat)+^{p_pow}"

    print(f"\n[{name}] (r={r}, |Z|={nZ}, F0^r={F0**r:.5f})")
    print(f"  EXACT theta'_Core = {thp_core:.6f} (F={thp_core/F0**r:.5f}) | Thm13.1 PSD-QP UB = {thm13_1_ub:.6f} (F={thm13_1_ub/F0**r:.5f}, root={(thm13_1_ub/F0**r)**(1/r):.5f}, qp_gap={(qp_min_ub-qp_min_lb):.2e})")
    print(f"  Quadratic mu^T F0 mu: at mu*={quad_at_mu_opt:.6f} (1+1/q={1+1/quad_at_mu_opt:.4f}) | min_QP={qp_min_ub:.6f} | unif_Z={quad_unif:.6f} (1+1/q={1+1/quad_unif:.4f})")
    print(f"  Uniform Z: max_Core(-u_hat)={max_neg_uhat:.5f} (vs 1/(F0^r-1)={1/(F0**r-1):.5f}, ratio={max_neg_uhat*(F0**r-1):.2f}x) | w_frac(u_hat<0)={w_frac_neg_uhat:.3f} | w_E[u_hat+]={w_E_pos_uhat:.5f}")
    print(f"  Optimal mu*: w_frac(mu_hat<0)={w_frac_neg_mu:.3f} | w_E[mu_hat+]={w_E_pos_mu:.5f} | 2-line lb on M^-1={(1/(F0**r-1)+w_E_pos_mu)/w_frac_neg_mu:.5f} (true M^-1={1/M_opt:.5f})")
    print(f"  Active holes ({n_act} pairs = {2*n_act} pts): non-edge fraction in G_S = {100*nonedge_frac:.1f}% ({non_edges}/{tot_pairs})")
    print(f"  Optimal y*>0 vs -u_hat: mean(-u_hat | kept)={mean_negu_kept:+.5f} vs zeroed={mean_negu_zero:+.5f} | 1-line analytic dual: {best_an/F0**r:.5f} ({best_an_desc})")

def main():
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

    M_opus = np.array(j41["S41_11_r4_audit"]["M"], dtype=int)
    H_opus = make_H(M_opus, b3_map["S41_11_Opus_r4"])
    xray_instance("S41-11 ORIG [8,9]", M_opus)
    xray_instance("S41-11 Edmonds [2,6]", gf7_rref_and_M(H_opus[:, [c for c in range(10) if c not in [2, 6]]]))

    H_r4_mm = np.array(d5['r4_minimax_champ']['H'], dtype=int)
    xray_instance("exp5 r=4 minimax [1,3] (n_sub42=0)", gf7_rref_and_M(H_r4_mm[:, [c for c in range(10) if c not in [1, 3]]]))

    base6 = [3, 6, 6, 0, 6, 0]
    Y6_neg = np.array([[base6[j-s] if j>=s else (-base6[j-s+6])%7 for j in range(6)] for s in range(6)])
    xray_instance("Y6_neg Dual-Bohr Pole (|Z|=612)", Y6_neg)

    bmap = {c["label"]: c for c in j41b["certified_r6_champions"]}
    H_187 = make_H(np.array(bmap["trkC2_187"]["M"], dtype=int), b3_map["WP41B_trkC2_187_r6"])
    xray_instance("trkC2_187 Edmonds [3,7,13]", gf7_rref_and_M(H_187[:, [c for c in range(15) if c not in [3, 7, 13]]]))

    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    H_th219 = make_H(np.array(c219["M"], dtype=int), b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"])
    xray_instance("th_219 Edmonds [0,3,10]", gf7_rref_and_M(H_th219[:, [c for c in range(15) if c not in [0, 3, 10]]]))

if __name__ == '__main__':
    main()
