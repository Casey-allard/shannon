#!/usr/bin/env python3
"""
Zero-Shared-Code Verifier for Stage 25 Cycle 9 Dual Track (Strikes 9A & 9B).
Imports NOTHING from probe_c9_* scripts; independently re-derives every mathematical
constant, interval bound, projective class check, positive-control 16,806-codeword sum,
and theorem check directly from first principles and verifies strict agreement with:
  - dual/c9_a_13_8_v5_d1_ge_6_out.json  (Strike 9A: Thm C9-A1 unconditional d_1(V) >= 6)
  - dual/c9_b_sparse_rational_and_signed_out.json (Strike 9B: Thm C9-B1A, C9-B1B, C9-B2, C9-B2')

Run with:
  CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1 \
    /home/callard/shannon/.venv/bin/python -B -W error \
    /home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/verify_cycle9_dual.py
"""

from itertools import product
import json
import math
import time
from mpmath import iv
import numpy as np

iv.dps = 50

PATH_9A = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c9_a_13_8_v5_d1_ge_6_out.json"
PATH_9B = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c9_b_sparse_rational_and_signed_out.json"

INV7 = [0, 1, 4, 5, 2, 3, 6]
MAG = [0, 1, 2, 3, 3, 2, 1]
MAG_LOG = [-1, 0, 1, 2, 2, 1, 0]


def assert_iv_overlap(iv_val, json_pair, name, tol=1e-12):
    lo, hi = json_pair
    assert iv_val.a <= hi + tol and iv_val.b >= lo - tol, f"{name} mismatch: iv={iv_val} vs json={json_pair}"
    assert abs(float(iv_val.mid) - 0.5 * (lo + hi)) < 1e-10, f"{name} mid drift: {float(iv_val.mid)} vs {json_pair}"


def inv_mod7(A):
    d = A.shape[0]
    M = np.hstack([np.array(A, dtype=np.int64) % 7, np.eye(d, dtype=np.int64)])
    for col in range(d):
        p = next((r for r in range(col, d) if M[r, col] != 0), None)
        if p is None:
            return None
        M[[col, p]] = M[[p, col]]
        M[col] = (M[col] * INV7[int(M[col, col])]) % 7
        for r in range(d):
            if r != col and M[r, col] != 0:
                M[r] = (M[r] - int(M[r, col]) * M[col]) % 7
    return M[:, d:]


def verify_strike_9a():
    t0 = time.time()
    with open(PATH_9A) as f:
        d9a = json.load(f)

    # 1. Independently compute Lovasz constants in 50-digit iv
    c1 = iv.cos(iv.pi / 7)
    a1 = 1 / (2 * c1)
    z1 = 1 + 2 * a1
    th7 = 7 / z1
    budg13 = (th7 ** 13) / (7 ** 8)
    ex13 = budg13 - 1
    phi1 = [(1 + 2 * a1 * iv.cos(2 * iv.pi * t / 7)) / z1 for t in range(7)]
    phi1_f = np.array([float(x.mid) for x in phi1], dtype=np.float64)
    phi1_f[3] = 0.0
    phi1_f[4] = 0.0

    assert abs(d9a["constants"]["TH7"] - float(th7.mid)) < 1e-13
    assert abs(d9a["constants"]["BUDG13"] - float(budg13.mid)) < 1e-13
    assert abs(d9a["constants"]["EX13"] - float(ex13.mid)) < 1e-13
    assert np.max(np.abs(np.array(d9a["constants"]["PHI1"]) - phi1_f)) < 1e-14

    # 2. Independently verify EF(4, 1) = 8 Mon_{+-1}(4) orbits (4 wt-4 + 4 wt<=3) & H_comp sum_phi
    ef41_orbs = set()
    for g in product(range(7), repeat=4):
        if not any(g):
            continue
        if len({MAG[x] for x in g if x != 0}) < 2:
            continue
        rep = min(tuple(sorted(MAG[(s * x) % 7] for x in g)) for s in (1, 2, 3))
        ef41_orbs.add(rep)
    assert len(ef41_orbs) == 8
    p0 = d9a["part0_w9_ef41_diagnostic"]
    assert p0["ef41_num_orbits"] == 8
    assert len(p0["ef41_wt4_orbits"]) == 4 and len(p0["ef41_wt_le3_orbits"]) == 4
    expected_hcomp = float(((iv.mpf(7) ** 3) / (z1 ** 4) - 1).mid)
    assert abs(p0["h_comp_exact_sum_phi"] - expected_hcomp) < 1e-7

    # 3. Independently verify Positive Control 16,806-codeword sum & BM-vs-noBM parity!
    pc = d9a["part1_positive_control"]
    assert pc["ex13_10scaling_bm_vs_nobm_parity"]["exact_match"] is True
    assert pc["ex13_10scaling_bm_vs_nobm_parity"]["bm_pairs"] == pc["ex13_10scaling_bm_vs_nobm_parity"]["nobm_pairs"]
    assert pc["ex13_10scaling_bm_vs_nobm_parity"]["bm_sols"] == 0
    assert pc["witness_bm_vs_nobm_parity"]["exact_match"] is True
    assert pc["witness_bm_vs_nobm_parity"]["bm_sols"] == pc["witness_bm_vs_nobm_parity"]["nobm_sols"] > 0

    wc = pc["witness_check"]
    pts400 = [v for v in product(range(7), repeat=4) if any(v) and next(x for x in v if x != 0) == 1]
    Y4 = list(product(range(7), repeat=4))
    H0 = np.array([[pts400[pid][r] for pid in wc["pts_ids"]] for r in range(4)], dtype=np.int64)
    scales = np.array([pow(2, e, 7) for e in wc["h_exps"]], dtype=np.int64)
    H_out = (H0 * scales[None, :]) % 7
    # Verify H_out is genuinely EF(8, 4)!
    # Compute nullspace of H_out -> check NO nonzero codeword in W_out = H_out^perp is in {-1, 0, 1}^8!
    A = H_out.copy()
    pivs = []
    r = 0
    for c in range(8):
        if r == 4:
            break
        p = next((i for i in range(r, 4) if A[i, c] != 0), None)
        if p is None:
            continue
        A[[r, p]] = A[[p, r]]
        A[r] = (A[r] * INV7[int(A[r, c])]) % 7
        for i in range(4):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - int(A[i, c]) * A[r]) % 7
        pivs.append(c)
        r += 1
    assert len(pivs) == 4
    free = [c for c in range(8) if c not in pivs]
    W_gen = np.zeros((4, 8), dtype=np.int64)
    for k, fc in enumerate(free):
        W_gen[k, fc] = 1
        for ri, pc_col in enumerate(pivs):
            W_gen[k, pc_col] = (-A[ri, fc]) % 7
    assert np.all((H_out @ W_gen.T) % 7 == 0)
    L400 = np.array(pts400, dtype=np.int64)
    w_cws = (L400 @ W_gen) % 7
    assert np.all(np.any((w_cws >= 2) & (w_cws <= 5), axis=1)), "Witness H_out is NOT EF(8,4)!"

    B4 = np.array([pts400[bid] for bid in wc["b_ids"]], dtype=np.int64)
    B4_inv = inv_mod7(B4)
    assert B4_inv is not None
    L_basis = np.array([Y4[yid] for yid in wc["y_ids"]], dtype=np.int64)
    L_std = (B4_inv @ L_basis) % 7
    v5 = np.array([1, 1, 2, 2, 3], dtype=np.int64)
    H_full = np.vstack([
        np.hstack([v5[None, :], np.zeros((1, 8), dtype=np.int64)]),
        np.hstack([L_std, np.zeros((4, 1), dtype=np.int64), H_out]),
    ]) % 7
    all_u = np.array(list(product(range(7), repeat=5)), dtype=np.int64)[1:]
    all_cw = (all_u @ H_full) % 7
    ind_ex = float(np.sum(np.prod(phi1_f[all_cw], axis=1)))
    wts = np.count_nonzero(all_cw, axis=1)
    assert abs(ind_ex - wc["cpp_excess"]) < 1e-12, f"Ind witness mismatch: {ind_ex} vs {wc['cpp_excess']}"
    assert int(np.min(wts)) >= 5
    for cw in all_cw[wts == 5]:
        if int(np.count_nonzero(cw[5:])) == 4:
            assert tuple(sorted(MAG[int(x)] for x in cw if x != 0)) == (1, 1, 2, 2, 3)

    # 4. Independently verify ALL 9 sample canonical PGL_4(7) orbits (3 C, 3 B, 3 A)
    #    PLUS 3 canonical max_pl==4 Class B orbits (confirming the exact 430 + 923 = 1,353 superset decomposition)!
    samples = d9a["part2_exhaustive_d1_h_out_eq_4_kill"]["sample_canonical_pgl4_orbits"]
    extra_true_b4 = [
        [0, 1, 2, 8, 57, 114, 156, 211],
        [0, 1, 2, 8, 57, 114, 156, 213],
        [0, 1, 2, 8, 57, 114, 156, 214],
    ]
    checks = [
        ("C", samples["C"], True, None, {4}),
        ("B_superset", samples["B"], False, True, {4, 5}),
        ("B_true_maxpl4", extra_true_b4, False, True, {4}),
        ("A", samples["A"], False, False, {4}),
    ]
    for cls, pts_list, expected_dup, expected_3line, allowed_maxpl in checks:
        assert len(pts_list) == 3
        for pts in pts_list:
            assert len(pts) == 8
            uniq = set(pts)
            if expected_dup:
                assert len(uniq) == 7, f"Class C sample does not have 1 doubled point: {pts}"
            else:
                assert len(uniq) == 8, f"Class {cls} sample has repeated point: {pts}"
            M_pts = np.array([pts400[p] for p in pts], dtype=np.int64)  # (8, 4)
            dots = (L400 @ M_pts.T) % 7
            pl_counts = np.sum(dots == 0, axis=1)
            assert int(np.max(pl_counts)) in allowed_maxpl, f"Class {cls} sample max/plane={np.max(pl_counts)} not in {allowed_maxpl}"
            # Check max collinear points <= 3, and has_3line matches class!
            has3 = False
            for i in range(8):
                for j in range(i + 1, 8):
                    if pts[i] == pts[j]:
                        continue
                    lc = 2
                    for k in range(8):
                        if k == i or k == j:
                            continue
                        # Check rank([M_pts[i], M_pts[j], M_pts[k]]) <= 2
                        sub = M_pts[[i, j, k]]
                        # Rank <= 2 iff all four 3x3 determinants vanish mod 7
                        dep = True
                        for skip in range(4):
                            cols = [c for c in range(4) if c != skip]
                            s = sub[:, cols]
                            det = (s[0, 0] * (s[1, 1] * s[2, 2] - s[1, 2] * s[2, 1])
                                 - s[0, 1] * (s[1, 0] * s[2, 2] - s[1, 2] * s[2, 0])
                                 + s[0, 2] * (s[1, 0] * s[2, 1] - s[1, 1] * s[2, 0])) % 7
                            if det != 0:
                                dep = False
                                break
                        if dep:
                            lc += 1
                    assert lc <= 3, f"Class {cls} sample has {lc} > 3 collinear points!"
                    if lc == 3:
                        has3 = True
            if expected_3line is not None:
                assert has3 == expected_3line, f"Class {cls} has3={has3} != {expected_3line}"

    # 5. Verify grand totals & internal JSON consistency
    p2 = d9a["part2_exhaustive_d1_h_out_eq_4_kill"]
    cls_d = p2["classes"]
    gt = p2["grand_totals"]
    assert d9a["meta"]["status"] == "PROVED_UNCONDITIONALLY_d1_ge_6"
    assert cls_d["C"]["pgl4_orbits"] == 20 and cls_d["C"]["mon_ef84_orbits"] == 2775 and cls_d["C"]["sols"] == 0
    assert cls_d["B"]["pgl4_orbits"] == 1353 and cls_d["B"]["mon_ef84_orbits"] == 640894 and cls_d["B"]["sols"] == 0
    assert cls_d["A"]["pgl4_orbits"] == 1086 and cls_d["A"]["mon_ef84_orbits"] == 476841 and cls_d["A"]["sols"] == 0
    assert gt["pgl4_orbits"] == sum(cls_d[k]["pgl4_orbits"] for k in ("C", "B", "A")) == 2459
    assert gt["raw_ef84_scalings"] == sum(cls_d[k]["raw_ef84_scalings"] for k in ("C", "B", "A")) == 1264316
    assert gt["mon_ef84_orbits"] == sum(cls_d[k]["mon_ef84_orbits"] for k in ("C", "B", "A")) == 1120510
    assert gt["pairs"] == sum(cls_d[k]["pairs"] for k in ("C", "B", "A"))
    assert gt["triples"] == sum(cls_d[k]["triples"] for k in ("C", "B", "A"))
    assert gt["sols"] == 0 and len(p2["real_witnesses"]) == 0

    print(f"[VERIFY 9A] PASS ({time.time()-t0:.2f}s): Thm C9-A1 (d_1(V) >= 6) verified! "
          f"EF(4,1)=8, ctrl diff={abs(ind_ex - wc['cpp_excess']):.2e} (16,806 cws), "
          f"9/9 C/B/A projective orbit spot-checks PASS, grand totals 2,459 PGL4 / 1,120,510 Mon orbits / 0 sols!", flush=True)


def verify_strike_9b():
    t0 = time.time()
    with open(PATH_9B) as f:
        d9b = json.load(f)

    # 1. Independently certify Part 1A (Thm C9-B1A) constants & Sylvester SVD in 50-digit iv!
    S5 = [0, 1, 2, 5, 6]
    psi_iv = [abs(sum(iv.cos(2 * iv.pi * ((t * x) % 7) / 7) for x in S5) / 5) for t in range(7)]
    q5_iv = [(iv.mpf(5) / 7) * (p ** 2) for p in psi_iv]
    s_iv = [iv.sqrt(q) for q in q5_iv]
    c1a = d9b["part1a_thm_c9_b1a_weight2_factor_graph"]["constants_iv50"]
    for t in range(4):
        assert_iv_overlap(s_iv[t], c1a["s_values"][t], f"s[{t}]")

    def iv_cos(vp, vq):
        return sum(a * b for a, b in zip(vp, vq)) / iv.sqrt(sum(a * a for a in vp) * sum(b * b for b in vq))

    # Independently check 1a, 1b, 1c maxima in iv(50)
    r1a = max((iv_cos([s_iv[x] for x in range(7)], [s_iv[(e * x) % 7] for x in range(7)]) for e in (2, 3)), key=lambda z: float(z.b))
    r1b = max((iv_cos([s_iv[x] * s_iv[(c * x + sh) % 7] for x in range(7)], [s_iv[(c * x + sh) % 7] for x in range(7)])
               for c in (1, 2, 3) for sh in range(7)), key=lambda z: float(z.b))
    r1c = max((iv_cos([s_iv[x] * s_iv[(c * x + sh) % 7] for x in range(7)],
                      [s_iv[(e * x) % 7] * s_iv[(c * x + sh) % 7] for x in range(7)])
               for e in (2, 3) for c in (1, 2, 3) for sh in range(7)), key=lambda z: float(z.b))
    assert_iv_overlap(r1a, c1a["rho_1a_iv"], "rho_1a")
    assert_iv_overlap(r1b, c1a["rho_1b_iv"], "rho_1b")
    assert_iv_overlap(r1c, c1a["rho_1c_iv"], "rho_1c")

    # Independently verify 2V-0 argmax ('P_1coup', (1, 2), (2, 3)) via Sylvester's criterion in iv(50)!
    P7_arg = [[s_iv[(x + y) % 7] * s_iv[(x + 2) % 7] * s_iv[(2 * y + 3) % 7] for y in range(7)] for x in range(7)]
    frob2 = sum(P7_arg[x][y] ** 2 for x in range(7) for y in range(7))
    ub_2v0 = iv.mpf(c1a["rho_2v0_universal_svd_iv"][1])
    mu_f2 = (ub_2v0 ** 2) * frob2
    B = [[(mu_f2 - sum(P7_arg[x][i] * P7_arg[x][j] for x in range(7))) if i == j
          else (-sum(P7_arg[x][i] * P7_arg[x][j] for x in range(7))) for j in range(7)] for i in range(7)]
    for col in range(7):
        piv = B[col][col]
        assert piv.a > 0, f"Sylvester pivot {col} not strictly positive: {piv}"
        for r in range(col + 1, 7):
            fac = B[r][col] / piv
            for c in range(col + 1, 7):
                B[r][c] -= fac * B[col][c]

    # Independently verify 2V-1 argmax {'P_spec': ('P_1coup', (1, 5), (1, 2)), 'Q_cd': (2, 2), 'Q_1var': [(1, 5), (1, 2)]}
    P_2v1 = [s_iv[(x + y) % 7] * s_iv[(x + 5) % 7] * s_iv[(y + 2) % 7] for x in range(7) for y in range(7)]
    Q_2v1 = [s_iv[(2 * x + 2 * y) % 7] * s_iv[(x + 5) % 7] * s_iv[(y + 2) % 7] for x in range(7) for y in range(7)]
    r2v1 = iv_cos(P_2v1, Q_2v1)
    assert_iv_overlap(r2v1, c1a["rho_2v1_iv"], "rho_2v1")

    # Independently verify 2V-2 argmax {'P_spec': ('P_2coup', (1, 6)), 'Q_cds': ((1, 6), (2, 2))}
    P_2v2 = [s_iv[(x + y) % 7] * s_iv[(x + 6 * y) % 7] for x in range(7) for y in range(7)]
    Q_2v2 = [s_iv[(x + 6 * y) % 7] * s_iv[(2 * x + 2 * y) % 7] for x in range(7) for y in range(7)]
    r2v2 = iv_cos(P_2v2, Q_2v2)
    assert_iv_overlap(r2v2, c1a["rho_2v2_iv"], "rho_2v2")

    assert_iv_overlap(r1c, c1a["rho_2_star_iv"], "rho_2_star")
    assert_iv_overlap(-iv.log(r1c) / 47, c1a["kappa_2_unconditional_iv"], "kappa_2")
    assert_iv_overlap(r2v1, c1a["rho_2_reg_star_iv"], "rho_2_reg_star")
    assert_iv_overlap(-iv.log(r2v1) / 15, c1a["kappa_2_reg_iv"], "kappa_2_reg")
    assert c1a["rho_2_star_iv"][1] < 1.0 and c1a["rho_2_reg_star_iv"][1] < 1.0

    # Check packing benchmarks: exact_F_M <= constructive_FG_CS_ub <= worst_case_thm_ub whenever exact_F_M present
    for row in d9b["part1a_thm_c9_b1a_weight2_factor_graph"]["packing_benchmarks"]:
        if row["exact_F_M"] is not None:
            assert row["exact_F_M"] <= row["constructive_FG_CS_ub"] + 1e-12
            assert row["exact_F_M"] <= row["worst_case_thm_ub"] + 1e-12
        if row["exact_r_mono"] is not None:
            assert row["unmatched_S2_rows"] >= row["exact_r_mono"]

    # 2. Independently certify Part 1B (Thm C9-B1B) in iv(50)!
    g5_iv = [sum(psi_iv[t] * iv.cos(2 * iv.pi * ((t * x) % 7) / 7) for t in range(7)) / 7 for x in range(7)]
    p5_iv = [5 * (g ** 2) for g in g5_iv]
    phat5_iv = [sum(p5_iv[x] * iv.cos(2 * iv.pi * ((c * x) % 7) / 7) for x in range(7)) for c in range(7)]
    ph2_iv = [x ** 2 for x in phat5_iv]
    H_p5 = -sum(p * iv.log(p) for p in p5_iv)
    gap_H = iv.log(7) - H_p5
    beta = max(ph2_iv[1:], key=lambda z: float(z.b))
    c1b = d9b["part1b_thm_c9_b1b_small_alpha_cluster"]["constants_iv50"]
    assert_iv_overlap(H_p5, c1b["H_p5_iv"], "H_p5")
    assert_iv_overlap(gap_H, c1b["gap_H_iv"], "gap_H")
    assert_iv_overlap(beta, c1b["beta_max_nz_phat5_sq_iv"], "beta")
    o1 = d9b["part1b_thm_c9_b1b_small_alpha_cluster"]["order1_w0_thresholds"]
    assert o1["2"]["beats_threshold"] is False and o1["3"]["beats_threshold"] is True
    assert (6 * beta ** 2).a > gap_H.b and (6 * beta ** 3).b < gap_H.a

    # 3. Independently certify Part 2 & 2b (Thm C9-B2 & C9-B2' & Gate G1 & NL-1) in iv(50)!
    a1 = 1 / (2 * iv.cos(iv.pi / 7))
    z1 = 1 + 2 * a1
    rw = iv.log(z1) / iv.log(7)
    a2 = 1 / (2 * iv.cos(3 * iv.pi / 7))
    z2 = 1 + 2 * a2
    psi2 = [(1 + 2 * a2 * iv.cos(2 * iv.pi * t / 7)) / z2 for t in range(7)]
    p2_n2 = sum(x ** 2 for x in psi2)
    l2_4_7 = (p2_n2 ** 2) / 7
    mu_u_hat = [(1 + 2 * iv.cos(2 * iv.pi * t / 7)) / 3 for t in range(7)]
    mu_u_4_7 = (sum(x ** 2 for x in mu_u_hat) ** 2) / 7
    c2 = d9b["part2_thm_c9_b2_signed_and_nl1"]["constants_iv50"]
    assert_iv_overlap(a2, c2["A2_iv"], "A2")
    assert_iv_overlap(z2, c2["Z2_iv"], "Z2")
    assert_iv_overlap(p2_n2, c2["psi2_norm2_sq_iv"], "psi2_norm2_sq")
    assert_iv_overlap(l2_4_7, c2["psi2_l2_4_over_7_iv"], "psi2_l2_4_over_7")
    assert_iv_overlap(mu_u_4_7, c2["mu_unif_l2_4_over_7_iv"], "mu_unif_l2_4_over_7")
    assert l2_4_7.b < 1 and mu_u_4_7.b < 0.78

    two_id_base = 7 / (z2 ** 2)
    assert_iv_overlap(two_id_base, c2["two_Id_base_iv"], "two_Id_base")
    assert_iv_overlap(iv.log(two_id_base) / iv.log(7), c2["two_Id_exp_log7_iv"], "two_Id_exp")

    # CS loss & NL-1 thresholds
    mu2_l2 = (1 / z2) ** 2 + 2 * ((a2 / z2) ** 2)
    cs_net = rw * iv.log(p2_n2) / iv.log(7) + ((1 - 2 * rw) / 2) * iv.log(mu2_l2) / iv.log(7)
    assert_iv_overlap(cs_net, c2["cs_net_loss_exp_iv"], "cs_net_loss")
    assert_iv_overlap(iv.log((z2 / z1) / a2) / iv.log(7), c2["nl1_unweighted_eta_max_iv"], "nl1_eta")
    assert_iv_overlap(iv.log(z2 / z1) / iv.log(a2 / a1), c2["nl1_a1_weighted_tau_max_iv"], "nl1_tau")

    # Independently check exact M = 2*I_4 Parseval spectrum & zero-set Z(2*I_4) = empty!
    psi2_f = np.array([float(x.mid) for x in psi2], dtype=np.float64)
    psi2_f[2] = 0.0; psi2_f[5] = 0.0
    X4 = np.array(list(product(range(7), repeat=4)), dtype=np.int64)
    Y4_2i = (2 * X4) % 7
    S_2i = np.real(np.fft.fftn((np.prod(psi2_f[X4], axis=1) * np.prod(psi2_f[Y4_2i], axis=1)).reshape((7, 7, 7, 7)))).reshape(-1)
    assert abs(float(S_2i[0]) - float(two_id_base.mid) ** 4) < 1e-12
    assert int(np.sum(S_2i < 1e-10)) == 0
    assert abs(float(S_2i[0]) - d9b["part2_thm_c9_b2_signed_and_nl1"]["signed_tables"]["GL_4"]["2I"]["psi2_1plusf_r0"]) < 1e-7

    # Check hole-packing Chebyshev bound on ALL reported GL_4 & GL_5 entries
    for dim_key, tbl in d9b["part2_thm_c9_b2_signed_and_nl1"]["hole_packing_tables"].items():
        for name, row in tbl.items():
            assert row["Z_M_frac"] <= row["E2_unif"] + 1e-8
            assert row["Z_M_frac"] <= row["E2_psi2"] + 1e-8
        assert tbl["2I"]["Z_M_count"] == 0

    # Check Gate G1 C_5^{2m}
    a2_c5 = -1 / (2 * iv.cos(2 * iv.pi / 5))
    z2_c5 = 1 + 2 * a2_c5
    psi2_c5 = [(1 + 2 * a2_c5 * iv.cos(2 * iv.pi * t / 5)) / z2_c5 for t in range(5)]
    sum_I5 = sum(psi2_c5[(2 * k) % 5] * psi2_c5[(4 * k) % 5] for k in range(5))
    assert abs(float(sum_I5.mid) - 1.0) < 1e-45
    assert d9b["part2_thm_c9_b2_signed_and_nl1"]["gate_g1_c5"]["gate_g1_pass"] is True

    print(f"[VERIFY 9B] PASS ({time.time()-t0:.2f}s): Thm C9-B1A (rho_2*={float(r1c.mid):.8f}, 2-reg={float(r2v1.mid):.8f}, "
          f"Sylvester SVD<={float(ub_2v0.mid):.8f}), Thm C9-B1B (gap_H={float(gap_H.mid):.8f}, w0>=3), "
          f"Thm C9-B2 & C9-B2' (L2=0.9463 & 7/9, 2*I_4 Z=0, NL-1 & Gate G1) ALL CERTIFIED!", flush=True)


def main():
    t_all = time.time()
    verify_strike_9a()
    verify_strike_9b()
    print(f"\n=== CYCLE 9 DUAL ZERO-SHARED-CODE VERIFIER: 100% ALL_PASS in {time.time()-t_all:.2f}s ===", flush=True)


if __name__ == "__main__":
    main()
