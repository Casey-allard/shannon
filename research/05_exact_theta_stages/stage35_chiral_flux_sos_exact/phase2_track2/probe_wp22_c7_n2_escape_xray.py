"""Stage 35 Phase 2 (Track 35-T2, WP2.2): Deep Primal-Dual X-Ray of Las_2(C_7^2) & Las_2^+(C_7^2)
+ Exact Test of Linearized/Edge-Indicator y_3 Cancellation on k=(0,3) and c_3=0 Umklapp!
"""
import json
import sys
import numpy as np
import cvxpy as cp

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/phase2_track2")
from probe_wp22_c7_las2_dual_anatomy import build_c7_midpoint_fourier


def main():
    n = 2
    half_gaps, k_orbs, orb_list, orb_map, B_by_k, ap_v, ap_wt = build_c7_midpoint_fourier(n)
    m_d = len(half_gaps)
    n_vars = len(orb_list)
    i1_v = orb_map[(1,)]
    k0 = (0, 0)

    # Compare pure Las_2 (free y) vs Las_2^+ (y >= 0) on C_7^2
    for tag, nonneg in [("Las_2 (free y)", False), ("Las_2^+ (y >= 0)", True)]:
        y = cp.Variable(n_vars, nonneg=nonneg)
        cons = []
        for k in k_orbs:
            mats = B_by_k[k]
            M_expr = sum(mats[v] * y[v] for v in range(n_vars) if np.max(np.abs(mats[v])) > 1e-13)
            if k == k0:
                ap_vec = cp.hstack([ap_wt * y[ap_v[i]] for i in range(m_d)])
                cons.append(
                    cp.bmat([
                        [np.array([[1.0]]), cp.reshape(ap_vec, (1, m_d), order="C")],
                        [cp.reshape(ap_vec, (m_d, 1), order="C"), M_expr],
                    ]) >> 0
                )
            else:
                cons.append(M_expr >> 0)
        prob = cp.Problem(cp.Maximize(49.0 * y[i1_v]), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        yv = y.value
        y1 = float(yv[i1_v])
        min_y3 = min(float(yv[v]) for v, o in enumerate(orb_list) if o[0] == 3)
        min_y4 = min(float(yv[v]) for v, o in enumerate(orb_list) if o[0] == 4)
        max_y3 = max(float(yv[v]) for v, o in enumerate(orb_list) if o[0] == 3)
        max_y4 = max(float(yv[v]) for v, o in enumerate(orb_list) if o[0] == 4)
        # Check M_{(0,3)} 2x2 submatrix [singleton 0 vs d*=(0,1)]
        idx_d = half_gaps.index((0, 1))
        M03 = sum(B_by_k[(0, 3)][v] * yv[v] for v in range(n_vars))
        sub = M03[np.ix_([0, idx_d], [0, idx_d])]
        # Check G_2^{flat} prediction of M03[0, idx_d] at same lambda = (49*y1) / th_7^2!
        c7 = np.cos(np.pi / 7.0)
        r1 = c7 / (1.0 + c7)
        th7 = 7.0 * r1
        lam = (49.0 * y1) / (th7**2)
        eta = {0: 1.0, 1: 1.0, 6: 1.0, 2: -np.cos(2*np.pi/7)/c7, 5: -np.cos(2*np.pi/7)/c7,
               3: np.cos(3*np.pi/7)/c7, 4: np.cos(3*np.pi/7)/c7}
        def E_flat(x):
            return eta[x[0] % 7] * eta[x[1] % 7]
        def G_tilde(x):
            return 1.0 - E_flat(x)
        # Compute y_Gibbs(G_2^flat) on every orbit!
        y_gibbs = np.zeros(n_vars)
        for v, o in enumerate(orb_list):
            sz = o[0]
            if sz == 1:
                y_gibbs[v] = lam * (r1**2)
            else:
                pts = o[1]
                prod_g = 1.0
                for a in range(sz):
                    for b in range(a + 1, sz):
                        diff = ((pts[a][0] - pts[b][0]) % 7, (pts[a][1] - pts[b][1]) % 7)
                        prod_g *= G_tilde(diff)
                y_gibbs[v] = (lam**sz) * (r1**(2 * sz)) * prod_g
        M03_gibbs = sum(B_by_k[(0, 3)][v] * y_gibbs[v] for v in range(n_vars))
        sub_g = M03_gibbs[np.ix_([0, idx_d], [0, idx_d])]
        # Also evaluate M_{01} using PURE 3-set indicator y_3 = lam^3 * r1^6 * 1_{I_3} (no E_n cross-term!)
        y_ind3 = y_gibbs.copy()
        for v, o in enumerate(orb_list):
            if o[0] == 3:
                y_ind3[v] = (lam**3) * (r1**6)
        M03_ind3 = sum(B_by_k[(0, 3)][v] * y_ind3[v] for v in range(n_vars))
        sub_i3 = M03_ind3[np.ix_([0, idx_d], [0, idx_d])]

        # Compute E[|I|^2] / M^2 from k=(0,0) apex / trace!
        # E[|I|^2] = sum_{x,y} y({x,y}) = 49*y1 + 49 * sum_{d != 0} 2 * y({d,-d}) (since each unordered pair has 2 ordered!)
        E_I2 = 49.0 * y1 + 49.0 * sum(2.0 * float(yv[ap_v[i]]) for i in range(1, m_d))
        M_val = 49.0 * y1
        print(f"\n=== [{tag}] val={M_val:.6f} (lam={lam:.4f}), E[|I|^2]/M^2={E_I2/(M_val**2):.6f} ===", flush=True)
        print(f"  y3 range: [{min_y3:.6f}, {max_y3:.6f}] (vs y1^3={y1**3:.6f})", flush=True)
        print(f"  y4 range: [{min_y4:.6f}, {max_y4:.6f}] (vs y1^4={y1**4:.6f})", flush=True)
        print(f"  M_(0,3)[0, d*] comparison at SAME lam={lam:.4f}:", flush=True)
        print(f"    OPTIMAL y*:     M00={sub[0,0]:.5f}, M11={sub[1,1]:.5f}, M01={sub[0,1]:+.5f}, CS_ratio=|M01|/sqrt(M00*M11)={abs(sub[0,1])/np.sqrt(sub[0,0]*sub[1,1]):.4f}", flush=True)
        print(f"    y_Gibbs(G_2):   M00={sub_g[0,0]:.5f}, M11={sub_g[1,1]:.5f}, M01={sub_g[0,1]:+.5f}, CS_ratio={abs(sub_g[0,1])/np.sqrt(sub_g[0,0]*sub_g[1,1]):.4f}", flush=True)
        print(f"    y_ind3 (1_I3):  M00={sub_i3[0,0]:.5f}, M11={sub_i3[1,1]:.5f}, M01={sub_i3[0,1]:+.5f}, CS_ratio={abs(sub_i3[0,1])/np.sqrt(sub_i3[0,0]*sub_i3[1,1]):.4f}", flush=True)
        # Check ratio of M01_opt / M01_gibbs and which blocks have min_eig == 0 (active duals!)
        active = []
        for k, c in zip(k_orbs, cons):
            M_k = sum(B_by_k[k][v] * yv[v] for v in range(n_vars))
            if k == k0:
                av = np.array([ap_wt * yv[ap_v[i]] for i in range(m_d)])
                M_k = np.block([[np.array([[1.0]]), av[None, :]], [av[:, None], M_k]])
            ev = np.linalg.eigvalsh(M_k)
            null_dim = int(np.sum(ev < 1e-4))
            active.append((k, null_dim, round(float(np.trace(c.dual_value)), 3)))
        print(f"  Nullspace dims & dual traces by k: {active}", flush=True)


if __name__ == "__main__":
    main()
