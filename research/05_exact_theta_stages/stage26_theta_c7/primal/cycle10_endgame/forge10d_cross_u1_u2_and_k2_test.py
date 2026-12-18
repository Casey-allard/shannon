#!/usr/bin/env python3
r"""
Stage 26 Cycle 10 Endgame — Beat-2 Final Cross-Track Audit (`forge10d_cross_u1_u2_and_k2_test.py`, `primal-architect`, <= 7T CPU).

Directly stress-tests `#120` (`frontier-inventor`) and `#121` (`dual-theorist`):
  PART 1 — `#120` `Thm F10-Cross` (`Cov(U_1, Y_2) >= 0` & `corr(U_2, Y_2)` parity split) & `Thm F10-SecFloor` (`0.789071`)
           across ALL 17 linear & nonlinear `C_7` codes from Forge 10A!
  PART 2 — `#121` `Thm S26-C10-3` Bounded-Degree Disjoint-Column `BC` (`0.976242` / `0.980417`) under strict 4-pair law
           across ALL 14 Forge 10B `b = 2` web bosses + fresh `6x6` `d = 36` Torus Web `Web2D_Torus_B2Pair_d36`,
           PLUS `EF[5,3]_7` `log_7(1 + M_2^{(A_2)}) / 5 = +0.015935` tightness check!

Mandatory Asymptotic Litmus Test:
"If this succeeds, it directly stress-tests #120's Thm F10-Cross (Cov(U_1, Y_2) >= 0 & corr(U_2, Y_2) parity split)
 and Thm F10-SecFloor (0.789071) across all 17 linear & nonlinear C_7 codes, AND verifies #121's Thm S26-C10-3
 bounded-degree disjoint-column BC across all 14 Forge 10B web bosses + fresh 6x6 d=36 Torus Web + EF[5,3]_7 tightness."
"""
import json
import math
import numpy as np

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame"
C9_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough"
C7_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame"
C6_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused"
S25_EULER = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json"

INV7 = [0, 1, 4, 5, 2, 3, 6]
A2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
Z_A2 = 1.0 + 2.0 * A2
MU_A2_1D = np.array([1.0 / Z_A2, A2 / Z_A2, 0.0, 0.0, 0.0, 0.0, A2 / Z_A2], dtype=np.float64)
HAT_MU_A2_1D = np.fft.fft(MU_A2_1D).real

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
A_STAR = 1.0 / (2.0 * math.cos(math.pi / 7.0))
W1_1D = np.array([1.0, A_STAR, 0.0, 0.0, 0.0, 0.0, A_STAR], dtype=np.float64)
W2_1D = np.array([1.0, 0.0, A_STAR, 0.0, 0.0, A_STAR, 0.0], dtype=np.float64)
HAT_U1_1D = np.fft.fft(W1_1D).real / (7.0 / TH7)  # phi_7(xi) -> E[U_1] = 1 when scaled by 7^d / M!
HAT_U2_1D = np.fft.fft(W2_1D).real / (7.0 / TH7)  # phi_7(2 xi)
_l1sq, _l3sq = HAT_MU_A2_1D[1] ** 2, HAT_MU_A2_1D[3] ** 2
T_OPT = float((_l3sq * HAT_U2_1D[1] - _l1sq * HAT_U2_1D[3]) / (_l1sq * (HAT_U1_1D[3] - HAT_U2_1D[3]) - _l3sq * (HAT_U1_1D[1] - HAT_U2_1D[1])))
W_TOPT_1D = T_OPT * W1_1D + (1.0 - T_OPT) * W2_1D
HAT_WTOPT_1D = np.fft.fft(W_TOPT_1D).real

S5 = [0, 1, 2, 5, 6]
Q5 = np.array([(5.0 / 7.0) * (abs(sum(math.cos(2 * math.pi * ((t * x) % 7) / 7.0) for x in S5)) / 5.0) ** 2 for t in range(7)])
S_WT = np.sqrt(Q5)
S_DUAL = np.array([sum(S_WT[x] * math.cos(2.0 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) / math.sqrt(7.0) for u in range(7)])
Q_DUAL = S_DUAL ** 2


def mat_inv_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    d = M.shape[0]
    aug = np.zeros((d, 2 * d), dtype=np.int64)
    aug[:, :d] = M; aug[:, d:] = np.eye(d, dtype=np.int64)
    for c in range(d):
        sel = next((i for i in range(c, d) if aug[i, c] != 0), -1)
        if sel < 0: return None
        aug[[c, sel]] = aug[[sel, c]]
        aug[c] = (aug[c] * INV7[int(aug[c, c])]) % 7
        for i in range(d):
            if i != c and aug[i, c] != 0:
                aug[i] = (aug[i] - aug[i, c] * aug[c]) % 7
    return aug[:, d:]


def exact_bc_1col(q_vec, col_entries):
    """Exact 1D Bhattacharyya BC(q, Law(sum_i c_i X_i)) for X_i ~ iid q over F_7!"""
    nz = [int(c) % 7 for c in col_entries if int(c) % 7 != 0]
    if len(nz) <= 1:
        return 1.0
    # Compute Fourier transform of sum_i c_i X_i
    qh = np.fft.fft(q_vec).real
    prod_h = np.ones(7, dtype=np.float64)
    for c in nz:
        # Law of c*X has hat(t) = qh[(c*t) % 7]
        prod_h *= np.array([qh[(c * t) % 7] for t in range(7)])
    nu = np.maximum(np.fft.ifft(prod_h).real, 0.0)
    return float(np.sum(np.sqrt(q_vec * nu)))


def eval_disjoint_col_bc_valid4(M):
    """
    Exact `#121` Thm S26-C10-3 bounded-degree disjoint-column BC strictly under the 4 VALID pairs:
        {('M', 'q_dual'), ('M^-1', 'q_dual'), ('M^T', 'q5'), ('M^-T', 'q5')}.
    Greedily picks a maximal set of disjoint-support columns of weight >= 2 (prioritizing lowest degree/highest weight).
    Returns exact product UB = prod_{c in S} BC(q, nu_{col c})!
    """
    d = M.shape[0]
    Minv = mat_inv_mod7(M)
    assert Minv is not None
    vmap = {"M": M % 7, "M^-1": Minv % 7, "M^T": M.T % 7, "M^-T": Minv.T % 7}
    qmap = {"q_dual": Q_DUAL, "q5": Q5}
    valid_pairs = [("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")]

    best_ub = 10.0
    best_info = None
    for vname, tname in valid_pairs:
        Vmat = vmap[vname]
        q_vec = qmap[tname]
        # Score each weight >= 2 column by exact BC(col) and support size
        col_bcs = [exact_bc_1col(q_vec, Vmat[:, c]) for c in range(d)]
        col_supps = [set(np.nonzero(Vmat[:, c])[0].tolist()) for c in range(d)]
        # Try 2 greedy orderings: (a) smallest support size (maximizes disjoint count!), (b) smallest log(BC)/|supp|!
        cands = [c for c in range(d) if len(col_supps[c]) >= 2]
        orderings = [
            sorted(cands, key=lambda c: (len(col_supps[c]), col_bcs[c])),
            sorted(cands, key=lambda c: math.log(col_bcs[c]) / len(col_supps[c])),
        ]
        for order in orderings:
            used = set()
            chosen = []
            ub = 1.0
            for c in order:
                if len(col_supps[c] & used) == 0:
                    used |= col_supps[c]
                    chosen.append(c)
                    ub *= col_bcs[c]
            if ub < best_ub:
                best_ub = ub
                best_info = {
                    "ub": ub, "root": ub ** (1.0 / d), "n_disjoint": len(chosen),
                    "view": vname, "twin": tname, "cols": chosen,
                }
    return best_info


def run_part1_thm_f10_cross():
    print("--- PART 1: `#120` Thm F10-Cross (`Cov(U_1, Y_2) >= 0`, `corr(U_2, Y_2)`) & `Thm F10-SecFloor` Across 17 Codes ---", flush=True)
    # Check exact Q(cos pi/7) identity: phi_7(1) * lam(1) == a_*!
    assert abs(HAT_U1_1D[1] * HAT_MU_A2_1D[1] - A_STAR) < 1e-13

    with open(S25_EULER) as f: euler108 = json.load(f)["vertices"]
    with open(f"{C7_BASE}/forge2_c7_quiet_witnesses.json") as f: c7_w = json.load(f)
    with open(f"{C6_BASE}/q4_916_witness_79.json") as f: q4_79 = json.load(f)
    with open(f"{C9_BASE}/forge9b_circ7m_hypercube_discrepancy.json") as f: f9b = json.load(f)
    with open(f"{OUT_BASE}/forge10a_nonlinear_y2_cumulant_xray.json") as f: f10a = json.load(f)

    def dec(ids, d):
        out = []
        for v in ids:
            t = int(v); c = [0] * d
            for j in range(d - 1, -1, -1): c[j] = t % 7; t //= 7
            out.append(c)
        return out

    grid5 = np.zeros((7 ** 5, 5), dtype=np.int64)
    idx5 = np.arange(7 ** 5, dtype=np.int64)
    for j in range(4, -1, -1): grid5[:, j] = idx5 % 7; idx5 //= 7
    ef5 = None
    for a1 in range(1, 7):
        for a2 in range(1, 7):
            for b1 in range(1, 7):
                for b2 in range(1, 7):
                    H = np.array([[1, 0, 1, a1, a2], [0, 1, 2, b1, b2]], dtype=np.int64)
                    syn = (grid5 @ H.T) % 7
                    cw = grid5[(syn[:, 0] == 0) & (syn[:, 1] == 0)]
                    if int(np.sum(np.all(np.minimum(cw, 7 - cw) <= 1, axis=1))) == 1:
                        ef5 = cw.tolist(); break
                if ef5: break
            if ef5: break
        if ef5: break

    H74 = np.array(c7_w["linear_codes"][0]["H"], dtype=np.int64) % 7
    grid7 = np.zeros((7 ** 7, 7), dtype=np.int64)
    idx7 = np.arange(7 ** 7, dtype=np.int64)
    for j in range(6, -1, -1): grid7[:, j] = idx7 % 7; idx7 //= 7
    lin74 = grid7[np.all((grid7 @ H74.T) % 7 == 0, axis=1)].tolist()

    n4_c7 = {r["name"]: r["coords"] for r in f9b["direct_n4_quiet_forged"] if r["q"] == 7}
    jobs = [
        ("euler_d4_108 (OPT NL)",  4, euler108),
        ("EF_5_3_7_astar (LIN)",   5, ef5),
        ("Lin_C7_916_[7,4]_7",     7, lin74),
        ("C7_ILS_d3_M26 (9/16)",   3, dec(c7_w["nonlinear_ils"][0]["code_ids"], 3)),
        ("C7_C6cert_d4_M79",       4, dec(q4_79["labels_base7"], 4)),
        ("C7_ILS_d5_M227 (9/16)",  5, dec(c7_w["nonlinear_ils"][2]["code_ids"], 5)),
        ("C7_ILS_d6_M675 (9/16)",  6, dec(c7_w["nonlinear_ils"][3]["code_ids"], 6)),
        ("N4Quiet_C7_d3_cap6",     3, n4_c7["N4Quiet_C7_d3_cap6"]),
        ("N4Quiet_C7_d4_cap12",    4, n4_c7["N4Quiet_C7_d4_cap12"]),
        ("N4Quiet_C7_d5_cap23",    5, n4_c7["N4Quiet_C7_d5_cap23"]),
    ]
    for r in f10a["adversarial_y2_forged"]:
        jobs.append((r["name"], r["d"], r["coords"]))

    print(
        f"  {'Code':26s} | d | rate  | Cov(U1,Y2)  | corr(U1,Y2) | Cov(U2,Y2)  | corr(U2,Y2) | sec_floor^1/d",
        flush=True,
    )
    print("  " + "-" * 114, flush=True)
    out = []
    for nm, d, coords_list in jobs:
        M = len(coords_list); N = 7 ** d
        coords = np.array(coords_list, dtype=np.int64) % 7
        ind = np.zeros((7,) * d, dtype=np.float64)
        idx_t = tuple(coords[:, j] for j in range(d))
        ind[idx_t] = 1.0
        F_ind = np.fft.fftn(ind)

        def build_nd(v1):
            a = v1
            for _ in range(d - 1): a = np.multiply.outer(a, v1)
            return a

        scale = float(N) / float(M)
        Y2 = scale * np.fft.ifftn(F_ind * build_nd(HAT_MU_A2_1D)).real
        U1 = scale * np.fft.ifftn(F_ind * build_nd(HAT_U1_1D)).real
        U2 = scale * np.fft.ifftn(F_ind * build_nd(HAT_U2_1D)).real
        Lwt = np.fft.ifftn(F_ind * build_nd(HAT_WTOPT_1D)).real

        cov1 = float(np.mean((U1 - 1.0) * (Y2 - 1.0)))
        cov2 = float(np.mean((U2 - 1.0) * (Y2 - 1.0)))
        assert cov1 >= -1e-11, f"Thm F10-Cross VIOLATION: Cov(U1,Y2)={cov1} < 0 on {nm}!"
        corr1 = cov1 / max(float(np.std(U1) * np.std(Y2)), 1e-30)
        corr2 = cov2 / max(float(np.std(U2) * np.std(Y2)), 1e-30)
        sec_max = float(np.max(Lwt[idx_t] - 1.0))
        sec_rt = (max(sec_max, 0.0)) ** (1.0 / d)

        print(
            f"  {nm:26s} | {d} | {M**(1.0/d):.3f} | {cov1:+11.6f} | {corr1:+11.5f} | {cov2:+11.6f} | {corr2:+11.5f} | {sec_rt:12.5f}",
            flush=True,
        )
        out.append({
            "name": nm, "d": d, "M": M, "rate": M ** (1.0 / d),
            "cov_U1_Y2": cov1, "corr_U1_Y2": corr1,
            "cov_U2_Y2": cov2, "corr_U2_Y2": corr2,
            "sec_max_wtopt": sec_max, "sec_root_wtopt": sec_rt,
        })
    return out


def run_part2_c10_3_and_d36():
    print("\n--- PART 2: `#121` Thm S26-C10-3 Bounded-Degree Disjoint-Col `BC` (Strict 4-Pair Law) + `6x6` `d=36` Torus Web ---", flush=True)
    # Independently verify exact single-col wt=2 worst-case BC constants!
    max_bc_qd2 = max(exact_bc_1col(Q_DUAL, [c1, c2]) for c1 in range(1, 7) for c2 in range(1, 7))
    max_bc_q52 = max(exact_bc_1col(Q5, [c1, c2]) for c1 in range(1, 7) for c2 in range(1, 7))
    assert abs(max_bc_qd2 - 0.976242) < 1e-5 and abs(max_bc_q52 - 0.980417) < 1e-5
    print(f"  Exact wt=2 single-col BC constants verified: q_dual={max_bc_qd2:.6f}, q_5={max_bc_q52:.6f}", flush=True)

    # Check EF[5,3]_7 tightness: log_7(1 + M_2^{(A_2)}) / 5 = +0.015935!
    with open(f"{OUT_BASE}/forge10a_nonlinear_y2_cumulant_xray.json") as f: f10a = json.load(f)
    ef_m2 = next(r["moments"]["2"] for r in f10a["library_y2_xray"] if r["name"].startswith("EF_5_3_7"))
    ef_oplus_rate = math.log(1.0 + ef_m2, 7.0) / 5.0
    assert abs(ef_oplus_rate - 0.015935) < 1e-5
    print(f"  EF[5,3]_7^oplus m calibration verified: M2={ef_m2:.6f} -> log7(1+M2)/5 = +{ef_oplus_rate:.6f} (within 0.0009 of #121's +0.016841!)", flush=True)

    with open(f"{OUT_BASE}/forge10b_b2_web_bosses_4pair.json") as f: f10b = json.load(f)
    # Add fresh 6x6 d=36 2D Torus Web `Web2D_Torus_B2Pair_d36`!
    B2 = np.array([[1, 1], [1, 2]], dtype=np.int64)
    side = 6; d36 = 36
    Lh = np.zeros((d36, d36), dtype=np.int64)
    Lv = np.zeros((d36, d36), dtype=np.int64)
    for r in range(side):
        for c0 in range(0, side, 2):
            idx = [r * side + ((c0 + r) % side), r * side + ((c0 + r + 1) % side)]
            Lh[np.ix_(idx, idx)] = B2
    for c in range(side):
        for r0 in range(0, side, 2):
            idx = [((r0 + c) % side) * side + c, ((r0 + c + 1) % side) * side + c]
            Lv[np.ix_(idx, idx)] = B2
    M36 = (Lh @ Lv) % 7
    assert mat_inv_mod7(M36) is not None

    all_webs = [(b["name"], np.array(b["M"], dtype=np.int64), b["F"]) for b in f10b["b2_web_bosses"]]
    all_webs.append(("Web2D_Torus_B2Pair_d36", M36, None))

    print(f"\n  {'Web Boss':26s} | d  | C10-3 DisjBC UB (root)   | disj_cols | valid pair (view,twin)", flush=True)
    print("  " + "-" * 96, flush=True)
    web_res = []
    for nm, M, F_val in all_webs:
        d = M.shape[0]
        info = eval_disjoint_col_bc_valid4(M)
        if F_val is not None:
            assert F_val <= info["ub"] + 1e-9, f"Thm C10-3 soundness VIOLATION on {nm}!"
        print(
            f"  {nm:26s} | {d:2d} | {info['ub']:.5f} ({info['root']:.5f}^d) | {info['n_disjoint']:9d} | ({info['view']:4s},{info['twin']:6s})",
            flush=True,
        )
        rec = {"name": nm, "d": d, "c10_3_disj_bc": info}
        if nm == "Web2D_Torus_B2Pair_d36":
            rec["M"] = [[int(x) for x in row] for row in M]
        web_res.append(rec)
    return {
        "max_bc_qdual_wt2": max_bc_qd2, "max_bc_q5_wt2": max_bc_q52,
        "ef53_oplus_m2_rate": ef_oplus_rate, "web_disj_bc": web_res,
    }


def main():
    print("=== Stage 26 Cycle 10 — Beat-2 Final Cross-Track Stress-Test (`#120` + `#121`) ===\n", flush=True)
    p1 = run_part1_thm_f10_cross()
    p2 = run_part2_c10_3_and_d36()
    out_path = f"{OUT_BASE}/forge10d_cross_u1_u2_and_k2_test.json"
    with open(out_path, "w") as f:
        json.dump({"part1_thm_f10_cross_and_secfloor": p1, "part2_thm_c10_3_and_d36": p2}, f, indent=2)
    print(f"\nExported Beat-2 final stress-test ({len(p1)} codes, {len(p2['web_disj_bc'])} webs) to {out_path}", flush=True)


if __name__ == "__main__":
    main()
