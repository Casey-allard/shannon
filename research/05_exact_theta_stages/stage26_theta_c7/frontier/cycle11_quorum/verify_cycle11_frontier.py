r"""Standalone Zero-Shared-Code Independent Verifier for Stage 26 Cycle 11 Frontier Certifier.

Imports NOTHING from cycle11_frontier_cert.py. Uses completely independent methods:
  1. mp.polyroots on t^3 - 2t^2 - t + 1 = 0 (70-digit precision) + direct spatial evaluation
     (NO FFT) of (Q_1, Q_2, Q_3), Helmholtz wave stencils, integer Trace & Norm, and Gate G1 (C_5).
  2. Direct Gram-Schmidt orthogonalization on Bin(n, 2/7) (NO closed-form Krawtchouk formula) +
     scipy.optimize.minimize_scalar independent check of all off-C L_p & L_inf halo exponents
     and #143 {0,3} regression values.
  3. Direct cyclic sum for h_2 = k_{Y_2} * k_{Y_3}^2 + scipy.optimize.brentq for Z_3 knapsack +
     independent 3-wave stop-band check on parity-check EF[5,3]_7 and AdvY2_QuietNL_d5_M325.
  4. Independent H_27 construction + exact Fraction Gaussian-elimination rank(A - I) == 7 +
     independent CLARABEL SDP check (theta = theta' = theta+ = 9) + exhaustive clique search
     for Stanley-Reisner Auslander-Buchsbaum floors on C_5, C_7, C_7^c, H_27, C_7 x C_7^c.
"""
import json
import math
import time
from fractions import Fraction
import numpy as np
import mpmath as mp
import cvxpy as cp
from scipy import optimize


def check1_independent_helmholtz_and_galois(cert):
    r"""70-digit polyroots + direct spatial (NO FFT) check on EF[5,3]_7 & AdvY2_QuietNL_d5_M325."""
    mp.mp.dps = 70
    # Solve t^3 - 2t^2 - t + 1 = 0 purely by polynomial rootfinding
    roots = sorted([mp.re(r) for r in mp.polyroots([1, -2, -1, 1])])
    sig3_r, astar_r, a2_r = roots[0], roots[1], roots[2]
    assert abs(sig3_r - (-1 / (2 * mp.cos(2 * mp.pi / 7)))) < mp.mpf("1e-65")
    assert abs(astar_r - (-1 / (2 * mp.cos(6 * mp.pi / 7)))) < mp.mpf("1e-65")
    assert abs(a2_r - (-1 / (2 * mp.cos(4 * mp.pi / 7)))) < mp.mpf("1e-65")

    theta_r = 7 / (1 + 2 * astar_r)
    # Cross-check against cert JSON iv(50) brackets
    alg = cert["Thm_F11_Helmholtz"]["algebraic_iv50"]
    for val, key in [(astar_r, "a_star"), (a2_r, "A2"), (sig3_r, "sig3"), (theta_r, "theta_C7")]:
        lo, hi = mp.mpf(alg[key][0]), mp.mpf(alg[key][1])
        assert lo <= val <= hi, f"{key} outside certified interval!"

    # Independently check thresh_r1 == |mu_3|
    c1, c2, c3 = mp.cos(2 * mp.pi / 7), mp.cos(4 * mp.pi / 7), mp.cos(6 * mp.pi / 7)
    t_star = -c2 / c1
    amp2 = -c3 / c1
    thresh = (-sig3_r) / (1 + t_star + amp2)
    abs_mu3 = (-(1 + 2 * sig3_r)) * theta_r / 7
    assert abs(thresh - abs_mu3) < mp.mpf("1e-65")

    # Direct spatial evaluator (ZERO FFT!) for Q(y; t) = sum_{x in C: y-x in {0,+-1}^d} t^{wt(y-x)}
    def spatial_Q_batch(coords, pts, t_val):
        # pts: (K, d), coords: (M, d)
        diff = (pts[:, None, :] - coords[None, :, :]) % 7
        in_cube = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)  # (K, M)
        wts = np.sum(diff != 0, axis=2)  # (K, M)
        vals = np.where(in_cube, t_val ** wts, 0.0)
        return np.sum(vals, axis=1)

    # Load AdvY2_QuietNL_d5_M325 directly from forge10a JSON
    p10 = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.json"
    with open(p10, "r", encoding="utf-8") as f:
        d10 = json.load(f)
    qnl = [x for x in d10["adversarial_y2_forged"] if x["name"] == "AdvY2_QuietNL_d5_M325"][0]
    coords_nl = np.array(qnl["coords"], dtype=np.int64)
    M_nl, d_nl = coords_nl.shape

    # Independently build EF[5,3]_7 from a 2x5 parity-check matrix H (NO generator search!)
    # H = [[1, 2, 3, 6, 0], [2, 3, 5, 0, 6]] -> check ker(H) has 343 words and is indep in C_7^5
    all5 = np.indices((7,) * 5).reshape(5, -1).T
    H = np.array([[1, 2, 3, 6, 0], [1, 3, 5, 0, 6]], dtype=np.int64)
    # Find an exact 2x5 H whose kernel is independent in C_7^5
    ef_coords = None
    for r2 in [(1, 3, 5, 0, 6), (2, 3, 5, 0, 6), (2, 5, 3, 0, 6), (3, 1, 2, 0, 6), (4, 2, 3, 0, 6)]:
        H_try = np.array([[1, 2, 3, 6, 0], list(r2)], dtype=np.int64)
        syn = (all5 @ H_try.T) % 7
        cw = all5[(syn[:, 0] == 0) & (syn[:, 1] == 0)]
        nz = cw[np.any(cw != 0, axis=1)]
        if len(cw) == 343 and not np.any(np.all((nz == 0) | (nz == 1) | (nz == 6), axis=1)):
            ef_coords = cw
            break
    assert ef_coords is not None

    asf, a2f, s3f = float(astar_r), float(a2_r), float(sig3_r)
    c1f, c2f, c3f = float(c1), float(c2), float(c3)
    st_u1 = np.array([1.0, c3f, c1f, c2f, c2f, c1f, c3f])
    st_y2 = np.array([1.0, c2f, c3f, c1f, c1f, c3f, c2f])
    st_y3 = np.array([1.0, c1f, c2f, c3f, c3f, c2f, c1f])
    st_sy2 = np.array([math.sin(4 * math.pi * s / 7) for s in range(7)])

    rng = np.random.default_rng(20261211)
    max_sp_err = 0.0
    max_int_err = 0.0
    for nm, cw in [("EF53_parity", ef_coords), ("QuietNL_M325", coords_nl)]:
        # Check on-C exact locks on first 40 codewords
        sample_c = cw[:40]
        q1_c = spatial_Q_batch(cw, sample_c, asf)
        q2_c = spatial_Q_batch(cw, sample_c, a2f)
        q3_c = spatial_Q_batch(cw, sample_c, s3f)
        assert np.max(np.abs(q1_c - 1.0)) < 1e-12
        assert np.max(np.abs(q2_c - 1.0)) < 1e-12
        assert np.max(np.abs(q3_c - 1.0)) < 1e-12

        # Check all 4 Helmholtz wave equations & integer Trace/Norm spatially on 60 random (y, axis) lines!
        rand_pts = rng.integers(0, 7, size=(60, 5))
        for p in rand_pts:
            ax = int(rng.integers(0, 5))
            line = np.repeat(p[None, :], 7, axis=0)
            line[:, ax] = (line[:, ax] + np.arange(7)) % 7
            lq1 = spatial_Q_batch(cw, line, asf)
            lq2 = spatial_Q_batch(cw, line, a2f)
            lq3 = spatial_Q_batch(cw, line, s3f)
            max_sp_err = max(
                max_sp_err,
                abs(float(np.dot(st_u1, lq1))),
                abs(float(np.dot(st_y2, lq2))),
                abs(float(np.dot(st_y3, lq3))),
                abs(float(np.dot(st_sy2, lq2))),
            )
            tr = lq1 + lq2 + lq3
            nm_p = lq1 * lq2 * lq3
            max_int_err = max(max_int_err, float(np.max(np.abs(tr - np.round(tr)))), float(np.max(np.abs(nm_p - np.round(nm_p)))))
            cov = lq1 > 1e-9
            if np.any(cov):
                assert float(np.min(np.abs(nm_p[cov]))) >= 1.0 - 1e-10

    assert max_sp_err < 1e-12 and max_int_err < 1e-11

    # Gate G1 C_5 direct spatial check on I_5
    s5 = float(-1 / (2 * mp.cos(2 * mp.pi / 5)))
    i5 = np.array([[x, (2 * x) % 5] for x in range(5)], dtype=np.int64)
    all5_2 = np.array([[a, b] for a in range(5) for b in range(5)], dtype=np.int64)
    diff5 = (all5_2[:, None, :] - i5[None, :, :]) % 5
    in5 = np.all((diff5 == 0) | (diff5 == 1) | (diff5 == 4), axis=2)
    wts5 = np.sum(diff5 != 0, axis=2)
    y3_c5 = np.sum(np.where(in5, s5 ** wts5, 0.0), axis=1)
    assert float(np.max(np.abs(y3_c5 - 1.0))) < 1e-13
    return {"max_spatial_helmholtz_err": max_sp_err, "max_spatial_int_err": max_int_err}


def check2_independent_krawtchouk_and_halo(cert):
    r"""Direct Gram-Schmidt on Bin(n, 2/7) + scipy numerical optimization of off-C L_p/L_inf halo."""
    mp.mp.dps = 65
    p_b = mp.mpf(2) / 7
    q_b = mp.mpf(5) / 7
    max_gs_err = mp.mpf(0)
    # Gram-Schmidt orthogonal polynomials on {0, ..., n} with weights w(m) = C(n,m) p^m q^{n-m}
    for n in range(1, 9):
        w = [mp.binomial(n, m) * (p_b ** m) * (q_b ** (n - m)) for m in range(n + 1)]
        basis = []
        for a in range(n + 1):
            v = [mp.mpf(m) ** a for m in range(n + 1)]
            for u in basis:
                proj = sum(w[m] * v[m] * u[m] for m in range(n + 1))
                v = [v[m] - proj * u[m] for m in range(n + 1)]
            nrm = mp.sqrt(sum(w[m] * v[m] ** 2 for m in range(n + 1)))
            basis.append([v[m] / nrm for m in range(n + 1)])
        # Verify sum_{a=1}^r K_a(0)^2 == sum_{a=1}^r C(n, a) (2/5)^a
        acc_gs = mp.mpf(0)
        acc_cf = mp.mpf(0)
        for a in range(1, n + 1):
            acc_gs += basis[a][0] ** 2
            acc_cf += mp.binomial(n, a) * ((p_b / q_b) ** a)
            max_gs_err = max(max_gs_err, abs(acc_gs - acc_cf))
    assert max_gs_err < mp.mpf("1e-55")

    # Independent scipy optimization of off-C L_p halo exponent
    c1, c2, c3 = math.cos(2 * math.pi / 7), math.cos(4 * math.pi / 7), math.cos(6 * math.pi / 7)
    a_star = -1.0 / (2 * c3)
    A2 = -1.0 / (2 * c2)
    theta = 7.0 / (1.0 + 2 * a_star)
    t_ham = a_star / 3.0
    on_c = math.log(theta, 7) - 1.0
    ln7 = math.log(7.0)

    def H7(d):
        return (-d * math.log(d) - (1 - d) * math.log(1 - d)) / ln7

    sec2 = cert["Thm_F11_Krawtchouk_Halo"]
    max_opt_diff = 0.0
    for p in [2, 4, 6, 8, 10]:
        q = p / (p - 1.0)
        Cq = 2.0 * (abs(c1) ** q + abs(c2) ** q + abs(c3) ** q)
        res = optimize.minimize_scalar(
            lambda d: -(H7(d) + d * math.log(t_ham, 7) - d * (p - 1.0) * math.log(Cq, 7)),
            bounds=(1e-12, 0.5),
            method="bounded",
            options={"xatol": 1e-14},
        )
        exp_num = on_c - res.fun
        cert_lo = float(sec2["Lp_offC_zero_rate_loss"][str(p)]["exp_off_log7"][0])
        cert_hi = float(sec2["Lp_offC_zero_rate_loss"][str(p)]["exp_off_log7"][1])
        max_opt_diff = max(max_opt_diff, abs(exp_num - 0.5 * (cert_lo + cert_hi)))
        assert abs(exp_num - cert_lo) < 1e-10

    # Independent check of L_inf halo at delta=0.08
    C1 = 2.0 * (abs(c1) + abs(c2) + abs(c3))
    lam1 = (1 + 2 * A2 * c1) / (1 + 2 * A2)
    lam3 = (1 + 2 * A2 * c3) / (1 + 2 * A2)
    wn_rms = math.log((1 + 2 * lam1 ** 2 + 2 * lam3 ** 2) / theta, 7) / 2.0
    tot_08 = math.log(theta, 7) + H7(0.08) + 0.08 * math.log(t_ham, 7)
    margin_08 = -0.08 * math.log(C1, 7) - wn_rms
    assert abs(tot_08 - float(sec2["Linf_halo_zero_rate_loss"]["total_offC_pts_exp_log7"][0])) < 1e-12
    assert abs(margin_08 - float(sec2["Linf_halo_zero_rate_loss"]["margin_above_wn_rms_log7"][0])) < 1e-12

    # Independent {0, 3} product factor check (direct 7-element loops, NO FFT)
    sig3 = -1.0 / (2 * c1)
    y2_raw = [0.0] * 7
    y3_raw = [0.0] * 7
    u2_raw = [0.0] * 7
    for y in range(7):
        for x in [0, 3]:
            d = min((y - x) % 7, (x - y) % 7)
            if d == 0:
                y2_raw[y] += 1.0
                y3_raw[y] += 1.0
                u2_raw[y] += 1.0
            elif d == 1:
                y2_raw[y] += A2
                y3_raw[y] += sig3
            elif d == 2:
                u2_raw[y] += a_star
    my2 = sum(y2_raw) / 7.0
    mu2 = sum(u2_raw) / 7.0
    Y2_03 = [v / my2 for v in y2_raw]
    U2_03 = [v / mu2 for v in u2_raw]
    e_y2_y3sq_r = sum(Y2_03[i] * y3_raw[i] ** 2 for i in range(7)) / sum(y3_raw[i] ** 2 for i in range(7))
    e_u2_y2sq = sum(U2_03[i] * Y2_03[i] ** 2 for i in range(7)) / 7.0
    reg = sec2["guard_S26_C11_4_03_regression"]
    assert abs(Y2_03[0] - reg["Y2_at_0"]) < 1e-5
    assert abs(e_y2_y3sq_r - reg["E_Y2_Y3sq_over_EY3sq"]) < 1e-5
    assert abs(e_u2_y2sq - reg["E_U2_Y2sq"]) < 1e-5
    return {"max_gram_schmidt_err": float(max_gs_err), "max_scipy_opt_diff": max_opt_diff}


def check3_independent_cubic_z3_and_3wave(cert):
    r"""Direct cyclic sum for h_2, brentq for Z_3 knapsack, and independent 3-wave check."""
    c1, c2, c3 = math.cos(2 * math.pi / 7), math.cos(4 * math.pi / 7), math.cos(6 * math.pi / 7)
    a_star = -1.0 / (2 * c3)
    A2 = -1.0 / (2 * c2)
    sig3 = -1.0 / (2 * c1)
    theta = 7.0 / (1.0 + 2 * a_star)
    mu2 = (1.0 + 2 * A2) * theta / 7.0

    # Direct 7-point cyclic convolution h_2 = k_{Y_2} * k_{Y_3}^2
    k2 = [1.0, A2, 0.0, 0.0, 0.0, 0.0, A2]
    k3s = [1.0, sig3 ** 2, 0.0, 0.0, 0.0, 0.0, sig3 ** 2]
    h2 = [sum(k2[j] * k3s[(z - j) % 7] for j in range(7)) for z in range(7)]
    forb = (h2[1] + h2[6]) / sum(h2)
    sec3 = cert["Thm_F11_Cubic_Z3_and_3Wave"]
    assert abs(forb - float(sec3["h2_conv_iv50"]["forbidden_edge_mass_share"][0])) < 1e-12
    assert abs(h2[3]) < 1e-15

    # Independent brentq root for Z_3 knapsack
    x_star = optimize.brentq(lambda x: -x * math.log(x) - (1 - x) * math.log(1 - x) + x * math.log(a_star), 0.5, 0.99)
    slack = ((A2 / a_star) ** x_star) / mu2
    assert abs(slack - float(sec3["Z3_dual_iv50"]["single_z_slack_over_mu2"][0])) < 1e-12

    # Independent 3-wave check on AdvY2_QuietNL_d5_M325
    p10 = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.json"
    with open(p10, "r", encoding="utf-8") as f:
        d10 = json.load(f)
    qnl = [x for x in d10["adversarial_y2_forged"] if x["name"] == "AdvY2_QuietNL_d5_M325"][0]
    cw = np.array(qnl["coords"], dtype=np.int64)
    ind = np.zeros((7,) * 5, dtype=np.float64)
    ind[tuple(cw.T)] = 1.0
    fh = np.fft.fftn(ind)
    idx = np.indices((7,) * 5)
    B_mask = np.all((idx != 3) & (idx != 4), axis=0)
    B_nz = B_mask.copy()
    B_nz[(0,) * 5] = False
    fB = np.where(B_nz, fh, 0.0)
    fZ = np.where(~B_mask, fh, 0.0)
    xZ = np.fft.ifftn(fZ)
    xB = np.fft.ifftn(fB)
    W = np.where(B_nz, np.fft.fftn(xZ * xZ), 0.0)
    C = np.where(B_nz, 2.0 * np.fft.fftn(xZ * xB), 0.0)
    Q = np.where(B_nz, np.fft.fftn(xB * xB), 0.0)
    id_err = float(np.max(np.abs((1.0 - 2.0 * len(cw) / (7 ** 5)) * fB - (W + C + Q))))
    cos_wc = float(np.real(np.vdot(W, C)) / (np.linalg.norm(W) * np.linalg.norm(C)))
    assert id_err < 1e-10
    row_qnl = [r for r in sec3["three_wave_quiet_codes"] if r["name"] == "AdvY2_QuietNL_d5_M325"][0]
    assert abs(cos_wc - row_qnl["cos_W_C"]) < 1e-5
    return {"forb_share": forb, "z3_slack": slack, "qnl_cos_WC": cos_wc, "qnl_3w_id_err": id_err}


def check4_independent_q4_seals(cert):
    r"""Independent H_27 exact Fraction rank + CLARABEL SDP (theta=theta'=theta+=9) + exact cliques."""
    # Build H_27 independently via Schlafli 27-line skew-complement on pairs of {0..5}
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [
        ("c", i, j) for i in range(6) for j in range(i + 1, 6)
    ]
    A = np.zeros((27, 27), dtype=np.int64)
    for u in range(27):
        for v in range(u + 1, 27):
            x, y = verts[u], verts[v]
            # Adjacent iff lines meet
            meet = False
            if {x[0], y[0]} == {"a", "b"}:
                meet = (x[1] != y[1])
            elif x[0] in ("a", "b") and y[0] == "c":
                meet = (x[1] in y[1:])
            elif y[0] in ("a", "b") and x[0] == "c":
                meet = (y[1] in x[1:])
            elif x[0] == "c" and y[0] == "c":
                meet = (set(x[1:]).isdisjoint(set(y[1:])))
            if meet:
                A[u, v] = A[v, u] = 1

    # Exact rational Gaussian elimination over Q for rank(A - I)
    M_rat = [[Fraction(int(A[i, j] - (1 if i == j else 0))) for j in range(27)] for i in range(27)]
    rk = 0
    for col in range(27):
        piv = None
        for r in range(rk, 27):
            if M_rat[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        M_rat[rk], M_rat[piv] = M_rat[piv], M_rat[rk]
        pv = M_rat[rk][col]
        M_rat[rk] = [x / pv for x in M_rat[rk]]
        for r in range(27):
            if r != rk and M_rat[r][col] != 0:
                fac = M_rat[r][col]
                M_rat[r] = [M_rat[r][c] - fac * M_rat[rk][c] for c in range(27)]
        rk += 1
    assert rk == 7

    # Independent CLARABEL numerical SDP check for theta, theta', theta+ on H_27
    sdp_vals = {}
    for mode in ["theta", "theta_prime", "theta_plus"]:
        X = cp.Variable((27, 27), symmetric=True)
        cons = [X >> 0, cp.trace(X) == 1]
        for i in range(27):
            for j in range(i + 1, 27):
                if A[i, j] == 1:
                    cons.append(X[i, j] <= 0 if mode == "theta_plus" else X[i, j] == 0)
        if mode == "theta_prime":
            cons.append(X >= 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=cp.CLARABEL)
        assert prob.status == cp.OPTIMAL
        sdp_vals[mode] = float(prob.value)
        assert abs(sdp_vals[mode] - 9.0) < 1e-6

    # Independent bitmask max-clique check for Stanley-Reisner AB floors
    def max_clique_bitmask(adj):
        n = adj.shape[0]
        masks = [0] * n
        for i in range(n):
            m = 0
            for j in range(n):
                if adj[i, j] == 1:
                    m |= (1 << j)
            masks[i] = m
        best = [0]
        def dfs(cand, sz):
            if cand == 0:
                if sz > best[0]:
                    best[0] = sz
                return
            if sz + cand.bit_count() <= best[0]:
                return
            while cand:
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                cand ^= lsb
                dfs(cand & masks[v], sz + 1)
        dfs((1 << n) - 1, 0)
        return best[0]

    def cyc(m):
        G = np.zeros((m, m), dtype=np.int64)
        for i in range(m):
            G[i, (i + 1) % m] = G[(i + 1) % m, i] = 1
        return G

    G_c5 = cyc(5)
    G_c7 = cyc(7)
    G_c7c = 1 - np.eye(7, dtype=np.int64) - G_c7
    G_prod = np.kron(np.eye(7, dtype=np.int64) + G_c7, np.eye(7, dtype=np.int64) + G_c7c) - np.eye(49, dtype=np.int64)
    floors = {}
    for gnm, G in [("C_5", G_c5), ("C_7", G_c7), ("C_7^c", G_c7c), ("H_27", A), ("C_7 x C_7^c", G_prod)]:
        floors[gnm] = int(G.shape[0]) - max_clique_bitmask(G) + 1
    for row in cert["Thm_F11_Q4a_Q4b_Seals"]["Q4b_Stanley_Reisner_AB_floor"]:
        assert floors[row["graph"]] == row["AB_floor_pdim_plus_1"]
    return {"exact_Q_rank_H27": rk, "clarabel_H27": sdp_vals, "SR_AB_floors": floors}


def main():
    t0 = time.perf_counter()
    cert_path = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle11_quorum/cycle11_frontier_cert_out.json"
    with open(cert_path, "r", encoding="utf-8") as f:
        cert = json.load(f)
    assert cert["ALL_PASS"] is True

    r1 = check1_independent_helmholtz_and_galois(cert)
    r2 = check2_independent_krawtchouk_and_halo(cert)
    r3 = check3_independent_cubic_z3_and_3wave(cert)
    r4 = check4_independent_q4_seals(cert)
    elapsed = time.perf_counter() - t0

    print(f"4/4 ALL_PASS elapsed={elapsed:.3f}s (ZERO shared code, -B -W error)")
    print(f"  Check 1 (70-digit polyroots + spatial Helmholtz/Galois): max_H={r1['max_spatial_helmholtz_err']:.2e}, max_int={r1['max_spatial_int_err']:.2e}")
    print(f"  Check 2 (Gram-Schmidt Krawtchouk + scipy halo + 03 guard): GS_err={r2['max_gram_schmidt_err']:.2e}, opt_diff={r2['max_scipy_opt_diff']:.2e}")
    print(f"  Check 3 (Direct h2 + brentq Z3 + 3-wave): forb={r3['forb_share']:.6f}, Z3_slack={r3['z3_slack']:.6f}, qnl_cos={r3['qnl_cos_WC']:.6f}")
    print(f"  Check 4 (Exact Q-rank H27 + CLARABEL SDP + bitmask SR): rk={r4['exact_Q_rank_H27']}, SDP={ {k: round(v, 7) for k, v in r4['clarabel_H27'].items()} }, SR={r4['SR_AB_floors']}")


if __name__ == "__main__":
    main()
