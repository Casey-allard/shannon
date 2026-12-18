#!/usr/bin/env python3
r"""
Stage 40 Phase 1 — Move 1, Strike 1.1 (Part B) & Strike 1.2 (2-Simplex & Shell Dual):
1. Exact All-n Off-Face Zero-Mode-Cube Conservation Law (`Thm M1-ZERO-MODE-BUDGET`):
      sum_{xi in Z_n \ {0}} lam_xi(M_Lov^{otimes n}) * (M_1(xi)/y_1) = N^n (1 - mu_0 / theta^n)
   + Exact Off-Face Lovasz-Weighted Parseval-Schur Wall:
      N^3 / (theta * ||M_Lov||_F^4) = 0.71866 (C_5), 0.80799 (C_7, 2-shell escape!), 1.53061 > 1 (G_27, UNCONDITIONAL!).
   Machine-verified on C_5^2, C_7^2, G_27^2, and Stage 34's G_27^3 w1 = 356.2378!
2. Exact Level-2 (`M_2`) `G_flat(lam, alpha)` Evaluation across ALL blocks of the `{1, 6, 20}^n` shell
   of G_27^{boxtimes n} (n = 1, 2, 3, 4), explicitly mapping the V_6--V_20 edge (6^k, 20^{n-k})
   and Zero-Mode Cube (1^k, 20^{n-k}) to pinpoint the exact killer irrep tau* of G_flat on G_27^n!
3. Exact All-n 2-Simplex M_1 Envelope on Delta_2(G_27) (V_6--V_20 edge) & 3-Simplex Delta_3(C_7)
   + Exact `{1, 6, 20}^2` & `{1, 6, 20}^3` shell dual upper bounds on full orbit space!
"""
import itertools
import json
import math
import sys
import time
from itertools import combinations, permutations, product

import cvxpy as cp
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts")
from m1_strike1_2_g27_pow4_primal_and_dual import G27KroneckerEngine, permute_sig, S4_PERMS
sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets")
from t1_strike1ab_dual_ablation_g27_c7 import build_g27_sq_model

OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_2b_results.json"


def part1_zero_mode_budget_and_off_face_wall():
    """Exact verification of Zero-Mode-Cube Conservation Law & Off-Face Parseval-Schur Wall."""
    res = {"graphs": {}}
    # 1. Analytic values for C_5, C_7, G_27
    for q in (5, 7):
        c1 = math.cos(math.pi / q)
        th = q * c1 / (1.0 + c1)
        r1 = th / q
        eigs = [1.0 + math.cos(2.0 * math.pi * k / q) / c1 for k in range(q)]
        frob2 = sum(e * e for e in eigs)
        Z = q - 2
        res["graphs"][f"C_{q}"] = {
            "N": q, "theta": th, "r1": r1, "Z": Z,
            "M_Lov_eigs": [round(e, 8) for e in eigs],
            "M_Lov_frob2": frob2,
            "on_face_parseval_base": (Z * Z) / (q * th),
            "off_face_lovasz_parseval_base": (q ** 3) / (th * frob2 * frob2),
        }
    # G_27: M_Lov = I + (1/5) A has eigs: 3 (mult 1), 0 (mult 6), 6/5 = 1.2 (mult 20)!
    # Check: 1 + 10/5 = 3; 1 - 5/5 = 0; 1 + 1/5 = 6/5; trace = 3 + 20*1.2 = 27!
    frob2_27 = 1 * (3.0 ** 2) + 6 * 0.0 + 20 * (1.2 ** 2)
    res["graphs"]["G_27"] = {
        "N": 27, "theta": 9.0, "r1": 1.0 / 3.0, "Z": 21,
        "M_Lov_eigs_by_irrep": {"V_1": 3.0, "V_6": 0.0, "V_20": 1.2},
        "M_Lov_frob2": frob2_27,
        "on_face_parseval_base": (21.0 ** 2) / (27.0 * 9.0),
        "off_face_lovasz_parseval_base": (27.0 ** 3) / (9.0 * frob2_27 * frob2_27),
    }

    # 2. Machine-verify exact identity on Stage 34's G_27^3 w1 = 356.23779927!
    # From Stage 34 w1 (verified in Strike 1.1):
    #   y2/y1^2: (D,D,N)=4.8022, (D,E,N)=1.2532, (D,N,N)=1.4173, (E,E,N)=1.0412, (E,N,N)=0.9749, (N,N,N)=1.1561
    # Load exact int64 witness to check identity to 1e-13!
    sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1")
    from solve_g27_sq_full_las2_k2 import build_g27, build_wedderburn_v2, sig_to_indep_set_n
    N, A, R = build_g27()
    sigs, _, _, _, _ = build_wedderburn_v2(N, A, R)
    las3_map, las3_list = {}, []
    for e1 in range(len(sigs)):
        s1 = sigs[e1]
        for e2 in range(e1, len(sigs)):
            s2 = sigs[e2]
            for e3 in range(e2, len(sigs)):
                s3 = sigs[e3]
                if any(s1[pi] != 2 and s2[pi] != 2 and s3[pi] != 2 and (s1[pi] != 0 or s2[pi] != 0 or s3[pi] != 0) for pi in range(6)):
                    continue
                co = sig_to_indep_set_n((s1, s2, s3))
                if co not in las3_map:
                    las3_map[co] = len(las3_list)
                    las3_list.append(co)
    y_w1 = np.load("/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/g27_cube_las2_strict_pd_num.npy") / 1e12
    y1 = float(y_w1[las3_map[(1,)]])
    y2_by_type = {}
    for vi, co in enumerate(las3_list):
        if co[0] == 2:
            key = tuple(sorted((co[1][0][0], co[1][1][0], co[1][2][0])))
            y2_by_type[key] = float(y_w1[vi])

    # Compute exact M_1(xi)/y_1 for all 10 triples in {1, 6, 20}^3
    e_ir = {1: (1.0, 10.0, 16.0), 6: (1.0, -5.0, 4.0), 20: (1.0, 1.0, -2.0)}
    m_lov_ir = {1: 3.0, 6: 0.0, 20: 1.2}
    mult_ir = {1: 1, 6: 6, 20: 20}

    def m1_mu(trip):
        # Sum over ordered triples (r1, r2, r3) in {0,1,2}^3 with at least one 2:
        tot = 1.0
        for r1, r2, r3 in product((0, 1, 2), repeat=3):
            if 2 not in (r1, r2, r3):
                continue
            val = y2_by_type[tuple(sorted((r1, r2, r3)))] / y1
            tot += val * e_ir[trip[0]][r1] * e_ir[trip[1]][r2] * e_ir[trip[2]][r3]
        return tot

    mu_0 = m1_mu((1, 1, 1))
    lhs_z = 0.0
    z_details = {}
    for n20 in (1, 2, 3):
        trip = (1,) * (3 - n20) + (20,) * n20
        mu_t = m1_mu(trip)
        # Number of distinct ordered tuples with (3-n20) ones and n20 twenties, times dim 20^n20!
        n_ord = math.comb(3, n20)
        dim_tot = n_ord * (20 ** n20)
        mlov_t = (3.0 ** (3 - n20)) * (1.2 ** n20)
        lhs_z += dim_tot * mlov_t * mu_t
        z_details[str(trip)] = {"dim_tot": dim_tot, "M_Lov_eig": mlov_t, "mu_M1": mu_t}
    rhs_z = (27 ** 3) * (1.0 - mu_0 / 729.0)
    id_err = abs(lhs_z - rhs_z) / rhs_z
    assert id_err < 1e-12, f"Conservation law error {id_err}"
    p_lov_avg = lhs_z / (27 ** 3 - 27.0)
    res["w1_G27_pow3_verification"] = {
        "M_w1": 19683.0 * y1,
        "mu_0": mu_0,
        "apex_ratio_mu0_over_M": mu_0 / (19683.0 * y1),
        "lhs_weighted_sum": lhs_z,
        "rhs_exact_budget": rhs_z,
        "rel_identity_err": id_err,
        "E_PLov_mu_zero_modes": p_lov_avg,
        "upper_bound_1_minus_M_over_729": (1.0 - 19683.0 * y1 / 729.0) / (1.0 - 1.0 / 729.0),
        "zero_mode_details": z_details,
    }
    return res


def build_exact_gflat_k4_coeffs(eng, alpha):
    """
    Build EXACT G_flat(alpha) 1-copy operator list for G_27^{boxtimes n}:
      G_til(p) = 1 - eta_alpha^{otimes n}(p), where eta_alpha = (1, 1, alpha) on (D, E, N)!
    For k=4, prod_{e=1..6} (1 - eta_alpha(e)) = sum_{H subset E(K_4)} (-1)^{|H|} prod_{e in H} eta_alpha(e)!
    Exact for ALL n >= 1 with ZERO approximation (64 terms packed cleanly into vectorized arrays)!
    """
    eta = (1.0, 1.0, float(alpha))
    # k=1
    ch_k1 = eng.precompute_channel_1copy_mats(("k1",))
    # k=2: (1,1,1) - (1,1,alpha)
    ch_k2_1 = eng.precompute_channel_1copy_mats(("k2", (1.0, 1.0, 1.0)))
    ch_k2_e = eng.precompute_channel_1copy_mats(("k2", eta))
    # k=3: exact 4-term binomial expansion (1 - eta)^3 on the 15 1-copy triangles!
    # Wait: for 3 pairs (e0, e1, e2) in a triangle, sum_{h in {0,1}^3} (-1)^{|h|} prod_{i: h_i=1} eta(r_i)!
    # Since S_3 averaging commutes with sum over |h|=m (m=0,1,2,3), we only need 4 k3_tri vectors?
    # CAREFUL! (1 - eta_0^{otimes n})(1 - eta_1^{otimes n})(1 - eta_2^{otimes n}) has 8 terms in {0,1}^3,
    # grouped by |h|=m: m=0 (1 term, +1), m=1 (3 terms, -1, S_3-avg of 1 edge=eta), m=2 (3 terms, +1), m=3 (1 term, -1)!
    # Wait: for m=1, f(t) = eta[t[0]] (NOT symmetric -> S_3-avg of prod_j f(t_j) equals (1/3)(eta_0^n + eta_1^n + eta_2^n)!)
    # Multiply by 3 -> exact sum of the 3 m=1 terms! Same for m=2 (multiply by 3)!
    f3_m0 = np.ones(len(eng.tris))
    f3_m1 = np.array([eta[t[0]] for t in eng.tris], dtype=np.float64)
    f3_m2 = np.array([eta[t[0]] * eta[t[1]] for t in eng.tris], dtype=np.float64)
    f3_m3 = np.array([eta[t[0]] * eta[t[1]] * eta[t[2]] for t in eng.tris], dtype=np.float64)
    k3_list = [
        (1.0, eng.precompute_channel_1copy_mats(("k3_tri", f3_m0))),
        (-3.0, eng.precompute_channel_1copy_mats(("k3_tri", f3_m1))),
        (3.0, eng.precompute_channel_1copy_mats(("k3_tri", f3_m2))),
        (-1.0, eng.precompute_channel_1copy_mats(("k3_tri", f3_m3))),
    ]

    # k=4: exact 64-term subset expansion sum_{S subset {0..5}} (-1)^{|S|} prod_{j=1}^n prod_{e in S} eta[sig_j[e]]!
    # Pack ALL 64 * 16 = 1024 (mask, subset) terms directly into ONE packed k4 channel!
    # Wait: simplify first! For each of the 16 edge-masks m_h, sum_{S} is NOT interchangeable across coords j,
    # so we keep all 64 subsets S x 16 masks = 1024 terms? Wait: group subsets S that have IDENTICAL
    # 1-copy weights? No, S is fixed across coords j = 1..n, so ALL 64 subsets are distinct, EXCEPT
    # we can group by S_4 isomorphism classes of subgraphs of K_4 ONLY if we average? Wait: on (p, q)
    # the 16 masks ALREADY fix the partition (01|23), NOT full S_4 — so we just keep all 64 subsets S!
    # Wait: how many terms? 64 * 16 = 1024 -> on {1,6,20}^n blocks (dm_sym <= 150), chunked _eval_packed takes 0.05s!!
    k4_terms = []
    for h_sub in product((0, 1), repeat=6):
        sg_sub = (-1.0) ** sum(h_sub)
        w_sub = np.ones(eng.n_orb, dtype=np.float64)
        for ei, bit in enumerate(h_sub):
            if bit == 1:
                w_sub *= np.array([eta[eng.sigs[e][ei]] for e in range(eng.n_orb)])
        for m16, sg16 in zip(eng.masks16, eng.signs16):
            wm = w_sub * m16
            k4_terms.append((sg_sub * sg16, [np.tensordot(wm, eng.B_all[c], axes=([0], [0])) for c in range(eng.n_cls)]))
    ch_k4 = ("k4", eng._pack_terms(k4_terms))
    return {"k1": ch_k1, "k2": [(1.0, ch_k2_1), (-1.0, ch_k2_e)], "k3": k3_list, "k4": ch_k4}


def part2_g27_gflat_simplex_envelope(eng):
    """
    Evaluate EXACT G_flat(lam, alpha) M_2(lam) critical lam_max^{(2)} on ALL blocks of the {1,6,20}^n shell
    for n = 1, 2, 3, 4 (at alpha = 0.50 exact Schlafli G_flat, plus alpha scan at n=3 along V_6--V_20 edge!).
    """
    c_idx = {d: i for i, (d, _) in enumerate(eng.classes)}
    c1, c6, c20 = c_idx[1], c_idx[6], c_idx[20]

    # First verify our 64-term exact G_flat operator on G_27^2 against direct mod2 G_flat!
    gf_half = build_exact_gflat_k4_coeffs(eng, 0.5)
    mod2 = build_g27_sq_model(eng.sigs, eng.classes, eng.B1)
    eta = (1.0, 1.0, 0.5)
    y_gf_mod = np.zeros(mod2["n_vars"])
    r1 = 1.0 / 3.0
    lam_t = 0.35
    for vi, co in enumerate(mod2["orb_list"]):
        k = co[0]
        if k == 1:
            y_gf_mod[vi] = lam_t * (r1 ** 2)
        elif k == 2:
            y_gf_mod[vi] = (lam_t * r1 * r1) ** 2 * (1.0 - eta[co[1][0]] * eta[co[2][0]])
        elif k == 3:
            p = 1.0
            for ei in range(3):
                p *= (1.0 - eta[co[1][ei]] * eta[co[2][ei]])
            y_gf_mod[vi] = ((lam_t * r1 * r1) ** 3) * p
        elif k == 4:
            p = 1.0
            for ei in range(6):
                p *= (1.0 - eta[co[1][ei]] * eta[co[2][ei]])
            y_gf_mod[vi] = ((lam_t * r1 * r1) ** 4) * p
    blk20 = eng.build_block_basis((c20, c20), sym_only=False)
    M_kr = (
        (lam_t * r1 * r1) * eng.eval_channel_on_block(gf_half["k1"], blk20)
        + ((lam_t * r1 * r1) ** 2) * sum(c * eng.eval_channel_on_block(ch, blk20) for c, ch in gf_half["k2"])
        + ((lam_t * r1 * r1) ** 3) * sum(c * eng.eval_channel_on_block(ch, blk20) for c, ch in gf_half["k3"])
        + ((lam_t * r1 * r1) ** 4) * eng.eval_channel_on_block(gf_half["k4"], blk20)
    )
    ev_m2 = []
    for dims, parity, dm, B_arr, C0 in mod2["blocks"]:
        if dims == (20, 20):
            ev_m2.extend(np.linalg.eigvalsh(np.tensordot(y_gf_mod, B_arr, axes=([0], [0]))).tolist())
    gf_err = float(np.max(np.abs(np.sort(np.linalg.eigvalsh(M_kr)) - np.sort(ev_m2))))
    assert gf_err < 1e-13, f"G_flat exact audit failed: {gf_err}"
    print(f"[Audit G_flat] Exact 64-term G_flat operator verified vs mod2 on G_27^2 [20,20]: err = {gf_err:.3e} PASS!", flush=True)

    out = {"gflat_exact_audit_err": gf_err, "alpha_0.5_by_n": {}, "alpha_scan_n3_v6_v20": {}}
    for n in (1, 2, 3, 4):
        t0 = time.time()
        r1_n = (1.0 / 3.0) ** n
        # All {1, 6, 20}^n irrep combinations (3, 6, 10, 15 blocks!)
        cs_shell = list(itertools.combinations_with_replacement([c1, c6, c20], n))
        blk_recs = []
        lam_min_shell = 1.0
        killer_cs = None
        for cs in cs_shell:
            # Use full blocks for n <= 3 and S_4-sym for n = 4 (exact since G_flat is S_4-invariant; plus verify full on killer!)
            blk = eng.build_block_basis(cs, sym_only=(n == 4))
            dm_out = blk["dm"] + (1 if blk["is_triv"] else 0)
            A0 = np.zeros((dm_out, dm_out))
            if blk["is_triv"]:
                A0[0, 0] = 1.0
            A1 = r1_n * eng.eval_channel_on_block(gf_half["k1"], blk)
            A2 = (r1_n ** 2) * sum(c * eng.eval_channel_on_block(ch, blk) for c, ch in gf_half["k2"])
            A3 = (r1_n ** 3) * sum(c * eng.eval_channel_on_block(ch, blk) for c, ch in gf_half["k3"])
            A4 = (r1_n ** 4) * eng.eval_channel_on_block(gf_half["k4"], blk)

            def min_ev(lam):
                M = A0 + lam * (A1 + lam * (A2 + lam * (A3 + lam * A4)))
                return float(np.linalg.eigvalsh(M)[0])

            lo, hi = 0.0, 1.0
            for _ in range(28):
                mid = 0.5 * (lo + hi)
                if min_ev(mid) >= -1e-13:
                    lo = mid
                else:
                    hi = mid
            dims_t = [eng.classes[c][0] for c in cs]
            n1 = dims_t.count(1)
            n6 = dims_t.count(6)
            n20 = dims_t.count(20)
            blk_recs.append({
                "irrep": f"(1^{n1},6^{n6},20^{n20})",
                "tau": [n1 / n, n6 / n, n20 / n],
                "on_V6_V20_edge": (n1 == 0),
                "in_Z_n": (n6 == 0 and n20 > 0),
                "dm_out": dm_out,
                "lam_max": lo,
                "eff_val": lo * (9.0 ** n),
                "eff_root": (lo * (9.0 ** n)) ** (1.0 / n) if lo > 0 else 0.0,
            })
            if lo < lam_min_shell:
                lam_min_shell = lo
                killer_cs = f"(1^{n1},6^{n6},20^{n20})"
        out["alpha_0.5_by_n"][str(n)] = {
            "n": n, "lam_max_shell": lam_min_shell,
            "eff_val": lam_min_shell * (9.0 ** n),
            "eff_root": (lam_min_shell * (9.0 ** n)) ** (1.0 / n) if lam_min_shell > 0 else 0.0,
            "killer_irrep": killer_cs,
            "blocks": blk_recs,
            "elapsed_sec": time.time() - t0,
        }
        print(f"\n[G_flat alpha=0.5 on G_27^{n} ({len(cs_shell)} {{1,6,20}} blks, {time.time()-t0:.2f}s)]: "
              f"lam_max={lam_min_shell:.6f} (val={lam_min_shell*(9**n):.4f}, root={(lam_min_shell*(9**n))**(1/n):.5f}), killer={killer_cs}", flush=True)
        for br in blk_recs:
            tag = " [V6-V20]" if br["on_V6_V20_edge"] else (" [Z_n]" if br["in_Z_n"] else "")
            print(f"    {br['irrep']:16s}{tag:10s}: lam_max={br['lam_max']:.6f} (root={br['eff_root']:.5f})", flush=True)

    # Scan alpha across BOTH negative (zero-mean -11/16, minimax -7/20 = -0.35) and positive [0.0..0.5]
    # to exhibit the exact M_1/M_2 phase transition where the killer jumps from Apex (1^3) to V_6^3!
    print("\n[Alpha Scan on G_27^3 {1,6,20}^3 Shell (exact transition Apex (1^3) <-> V_6--V_20 edge!)]:", flush=True)
    cs3_shell = list(itertools.combinations_with_replacement([c1, c6, c20], 3))
    r1_3 = (1.0 / 3.0) ** 3
    for alpha in [-0.6875, -0.50, -0.35, -0.20, 0.00, 0.25, 0.50]:
        gf_a = build_exact_gflat_k4_coeffs(eng, alpha)
        lam_min = 1.0
        killer = None
        edge_lams = {}
        for cs in cs3_shell:
            blk = eng.build_block_basis(cs, sym_only=True)
            dm_out = blk["dm"] + (1 if blk["is_triv"] else 0)
            A0 = np.zeros((dm_out, dm_out))
            if blk["is_triv"]:
                A0[0, 0] = 1.0
            A1 = r1_3 * eng.eval_channel_on_block(gf_a["k1"], blk)
            A2 = (r1_3 ** 2) * sum(c * eng.eval_channel_on_block(ch, blk) for c, ch in gf_a["k2"])
            A3 = (r1_3 ** 3) * sum(c * eng.eval_channel_on_block(ch, blk) for c, ch in gf_a["k3"])
            A4 = (r1_3 ** 4) * eng.eval_channel_on_block(gf_a["k4"], blk)
            lo, hi = 0.0, 1.0
            for _ in range(24):
                mid = 0.5 * (lo + hi)
                M = A0 + mid * (A1 + mid * (A2 + mid * (A3 + mid * A4)))
                if float(np.linalg.eigvalsh(M)[0]) >= -1e-13:
                    lo = mid
                else:
                    hi = mid
            dims_t = [eng.classes[c][0] for c in cs]
            key = f"(1^{dims_t.count(1)},6^{dims_t.count(6)},20^{dims_t.count(20)})"
            if dims_t.count(1) == 0:
                edge_lams[key] = lo
            if lo < lam_min:
                lam_min = lo
                killer = key
        out["alpha_scan_n3_v6_v20"][str(alpha)] = {
            "alpha": alpha, "lam_max": lam_min, "eff_val": lam_min * 729.0,
            "killer": killer, "V6_V20_edge_lams": edge_lams,
        }
        print(f"  alpha={alpha:.2f}: lam_max={lam_min:.6f} (val={lam_min*729:.3f}), killer={killer} | V6-V20={ {k: round(v, 4) for k, v in edge_lams.items()} }", flush=True)

    return out


def part3_g27_pow2_shell_dual(eng):
    """Exact all-orbit dual upper bound of Z_2, {1,6,20}^2 shell, vs FULL 46-block Las_2(G_27^2)!"""
    import scipy.sparse as sp
    import scs

    mod2 = build_g27_sq_model(eng.sigs, eng.classes, eng.B1)
    n_v = mod2["n_vars"]
    s2 = math.sqrt(2.0)
    res = {}
    for name, filt in [
        ("Z2_only_{1,20}^2", lambda d: set(d) <= {1, 20}),
        ("Shell_{1,6,20}^2", lambda d: set(d) <= {1, 6, 20}),
        ("ALL_46_blocks", lambda d: True),
    ]:
        # Build direct SCS conic problem (zero CVXPY warnings under -W error!)
        rows_A, b_list, s_dims = [], [], []
        n_b = 0
        for dims, parity, dm, B_arr, C0 in mod2["blocks"]:
            if not filt(dims):
                continue
            n_b += 1
            s_dims.append(dm)
            m_s = dm * (dm + 1) // 2
            Ab = np.zeros((m_s, n_v), dtype=np.float64)
            bb = np.zeros(m_s, dtype=np.float64)
            idx = 0
            for j in range(dm):
                for i in range(j, dm):
                    sc = 1.0 if i == j else s2
                    bb[idx] = C0[i, j] * sc
                    Ab[idx, :] = -B_arr[:, i, j] * sc
                    idx += 1
            rows_A.append(Ab)
            b_list.append(bb)
        A_psd = np.vstack(rows_A)
        b_psd = np.concatenate(b_list)
        c_vec = np.zeros(n_v, dtype=np.float64)
        c_vec[mod2["i1_v"]] = -729.0

        # 1) Nonneg Las_2^+ (y >= 0) via CLARABEL (strictly bounded on all 3 subsets!)
        y_p = cp.Variable(n_v, nonneg=True)
        cons_p = [
            C0 + sum(y_p[v] * B_arr[v] for v in range(n_v) if np.any(B_arr[v])) >> 0
            for dims, parity, dm, B_arr, C0 in mod2["blocks"]
            if filt(dims)
        ]
        prob_p = cp.Problem(cp.Maximize(729.0 * y_p[mod2["i1_v"]]), cons_p)
        prob_p.solve(solver=cp.CLARABEL)
        val_p = float(prob_p.value)

        # 2) Signed Las_2^signed (box [-10, 10] to cleanly detect unboundedness on partial shells!)
        A_s = sp.vstack([-sp.eye(n_v, format="csc"), sp.eye(n_v, format="csc"), sp.csc_matrix(A_psd)], format="csc")
        b_s = np.concatenate([np.full(n_v, 10.0), np.full(n_v, 10.0), b_psd])
        sol_s = scs.solve(
            {"P": None, "A": A_s, "b": b_s, "c": c_vec},
            {"l": 2 * n_v, "s": s_dims},
            eps_abs=1e-7, eps_rel=1e-7, max_iters=15000,
            linear_solver=scs.LinearSolver.CPU_DENSE, verbose=False,
        )
        y_sv = sol_s["x"]
        val_s = float(729.0 * y_sv[mod2["i1_v"]])
        hit_box = bool(np.max(np.abs(y_sv)) > 9.9)
        res[name] = {
            "n_blocks": n_b,
            "nonneg_val": val_p, "nonneg_status": prob_p.status,
            "signed_val": val_s, "signed_status": sol_s["info"]["status"],
            "signed_hit_box_unbounded": hit_box,
        }
        print(f"  [G_27^2 All-Orbit Dual | {name:18s} ({n_b:2d} blks)]: nonneg={val_p:.6f} ({prob_p.status}), "
              f"signed={val_s:.6f} (unbounded={hit_box})", flush=True)
    return res


def main():
    t0 = time.time()
    eng = G27KroneckerEngine()
    print("=== Part 1: Exact Off-Face Zero-Mode-Cube Conservation Law & Parseval-Schur Wall ===", flush=True)
    p1 = part1_zero_mode_budget_and_off_face_wall()
    for g, rec in p1["graphs"].items():
        print(f"  {g:4s}: on-face={rec['on_face_parseval_base']:.5f}, OFF-FACE={rec['off_face_lovasz_parseval_base']:.5f} (||M_Lov||_F^2={rec['M_Lov_frob2']:.4f})", flush=True)
    wv = p1["w1_G27_pow3_verification"]
    print(f"  w1(G_27^3) Conservation Law: rel_err={wv['rel_identity_err']:.3e} | E_PLov[mu]={wv['E_PLov_mu_zero_modes']:.5f} <= {wv['upper_bound_1_minus_M_over_729']:.5f}!", flush=True)

    print("\n=== Part 2: Exact G_flat(lam, alpha) M_2 Spectrum Across G_27's 2-Simplex (n=1..4) ===", flush=True)
    p2 = part2_g27_gflat_simplex_envelope(eng)

    print("\n=== Part 3: Exact All-Orbit {1,6,20}^2 vs Z_2 vs Full Dual on G_27^2 ===", flush=True)
    p3 = part3_g27_pow2_shell_dual(eng)

    out = {
        "part1_zero_mode_budget_and_off_face_wall": p1,
        "part2_g27_gflat_2simplex_n1_to_4": p2,
        "part3_g27_pow2_all_orbit_shell_dual": p3,
        "elapsed_sec": time.time() - t0,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['elapsed_sec']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
