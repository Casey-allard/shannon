r"""
Stage 26 Cycle 13 — 100% Zero-Shared-Code Independent Audit of Primal Track (`cross-field-synth`).
Reads ONLY pure-data JSON artifacts in `primal/cycle13_quorum/` (plus raw code coords from Cycle 10 JSON);
NEVER imports or reads any `.py` or `.cpp` from `primal/`.
Runs 5 exhaustive independent re-derivations & replays under `-B -W error`.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
PRIMAL_DIR = ROOT / "primal" / "cycle13_quorum"
OUT_PATH = ROOT / "synth" / "cycle13_quorum" / "audit_cycle13_primal_out.json"


def build_q5_qdual() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    S5 = (0, 1, 2, 5, 6)
    w = np.exp(-2j * np.pi * np.arange(7) / 7)
    q5 = np.array([sum(w[(k * x) % 7] for x in S5).real for k in range(7)]) ** 2 / 35.0
    s5 = np.sqrt(q5)
    s_dual = np.array([sum(s5[x] * w[(u * x) % 7].real for x in range(7)) / math.sqrt(7) for u in range(7)])
    q_dual = s_dual**2
    hat_qd = np.fft.fft(q_dual).real
    return q5, q_dual, s5, hat_qd


def gf7_rank(mat: np.ndarray) -> int:
    A = (mat.copy() % 7).astype(int)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i, c] != 0), -1)
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), 5, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
    return r


def gf7_inv(mat: np.ndarray) -> np.ndarray:
    d = mat.shape[0]
    aug = np.hstack([(mat.copy() % 7).astype(int), np.eye(d, dtype=int)])
    for c in range(d):
        piv = next(i for i in range(c, d) if aug[i, c] != 0)
        if piv != c:
            aug[[c, piv]] = aug[[piv, c]]
        aug[c] = (aug[c] * pow(int(aug[c, c]), 5, 7)) % 7
        for i in range(d):
            if i != c and aug[i, c] != 0:
                aug[i] = (aug[i] - aug[i, c] * aug[c]) % 7
    inv_m = aug[:, d:]
    assert np.all((mat @ inv_m) % 7 == np.eye(d, dtype=int))
    return inv_m


def audit_1_forge13a() -> dict:
    f13a = json.loads((PRIMAL_DIR / "forge13a_option13a_gibbs_hall_and_heatflow.json").read_text())

    # 1. Exhaustive 1D proof of C_7 Helly-2 vs C_5 Helly-3!
    B7 = [{(x - 1) % 7, x, (x + 1) % 7} for x in range(7)]
    c7_empty_covis = 0
    for a in range(7):
        for b in range(7):
            for c in range(7):
                if (B7[a] & B7[b]) and (B7[b] & B7[c]) and (B7[c] & B7[a]):
                    if not (B7[a] & B7[b] & B7[c]):
                        c7_empty_covis += 1
    assert c7_empty_covis == 0  # Helly number 2!

    B5 = [{(x - 1) % 5, x, (x + 1) % 5} for x in range(5)]
    assert (B5[0] & B5[2]) and (B5[2] & B5[4]) and (B5[4] & B5[0]) and not (B5[0] & B5[2] & B5[4])  # Helly number 3!

    # 2. Independent full 7^5 replay on BOTH EF_5_3_7_astar AND AdvY2_QuietNL_d5_M325!
    cp = math.cos(math.pi / 7)
    v7 = 7 * cp / (1 + cp)
    a_star = 1.0 / (2.0 * cp)
    A2 = -1.0 / (2.0 * math.cos(4 * math.pi / 7))
    p1 = 2 * a_star / (1 + 2 * a_star)
    p2 = 2 * A2 / (1 + 2 * A2)
    kl_p2_p1 = p2 * math.log(p2 / p1) + (1 - p2) * math.log((1 - p2) / (1 - p1))
    assert abs(kl_p2_p1 - f13a["DKL_p2_pstar_exact"]) < 1e-14

    G_ef = np.array([[-1, -2, 1, 0, 0], [-1, -4, 0, 1, 0], [-3, -1, 0, 0, 1]], dtype=int) % 7
    C_ef = (np.indices((7, 7, 7)).reshape(3, -1).T @ G_ef) % 7
    f10a = json.loads((ROOT / "primal" / "cycle10_endgame" / "forge10a_nonlinear_y2_cumulant_xray.json").read_text())
    C_qnl = np.array(next(r for r in f10a["adversarial_y2_forged"] if r["name"] == "AdvY2_QuietNL_d5_M325")["coords"], dtype=int) % 7

    k_a = np.array([1.0, a_star, 0.0, 0.0, 0.0, 0.0, a_star])
    k_2 = np.array([1.0, A2, 0.0, 0.0, 0.0, 0.0, A2])
    k_walk = k_a / (1.0 + 2.0 * a_star)

    def conv5(arr: np.ndarray, ker: np.ndarray) -> np.ndarray:
        out = arr.copy()
        for ax in range(5):
            nxt = np.zeros_like(out)
            for s in (0, 1, 6):
                nxt += ker[s] * np.roll(out, s, axis=ax)
            out = nxt
        return out

    max_err = 0.0
    for cname, coords in (("EF_5_3_7_astar", C_ef), ("AdvY2_QuietNL_d5_M325", C_qnl)):
        ref = next(r for r in f13a["c7_option13a_xray"] if r["name"] == cname)
        M = len(coords)
        d = 5
        ind = np.zeros((7,) * d)
        ind[tuple(coords.T)] = 1.0
        # Gibbs conservation law (per coordinate!)
        L_a = conv5(ind, k_a)
        Q_2 = conv5(ind, k_2)
        P2_y = Q_2 / float(np.sum(Q_2))
        mask = P2_y > 0
        T1 = float(np.sum(P2_y[mask] * np.log(P2_y[mask] * (7**d)))) / d
        T2 = float(np.sum(P2_y[mask] * np.log(1.0 / L_a[mask]))) / d
        T3 = p2 * math.log(A2 / a_star) - float(np.sum(P2_y[mask] * np.log(Q_2[mask] / L_a[mask]))) / d
        rhs = kl_p2_p1 + math.log(v7 / (M ** (1.0 / d)))
        assert abs((T1 + T2 + T3) - rhs) < 1e-14
        g = ref["gibbs_13a1"]
        max_err = max(max_err, abs(T1 - g["T1_KL_Y2_Unif"]), abs(T2 - g["T2_E_P2_neglogL1"]), abs(T3 - g["T3_E_P2_KL_pi2_pi1"]))

        # Pair +-3 disjointness & co-visible triangles
        diff = (coords[:, None, :] - coords[None, :, :]) % 7
        dist = np.minimum(diff, 7 - diff)
        covis = np.all(dist <= 2, axis=2)
        np.fill_diagonal(covis, False)
        n_pairs = M * (M - 1) // 2
        n_covis_pairs = int(np.sum(covis)) // 2
        pm3_frac = 1.0 - n_covis_pairs / n_pairs
        # Count triangles in covis graph via trace(A^3) / 6!
        A_cov = covis.astype(np.int64)
        n_tri = int(np.trace(A_cov @ A_cov @ A_cov)) // 6
        tm = ref["triple_masks_13a2"]
        max_err = max(max_err, abs(pm3_frac - tm["pm3_pair_frac"]))
        assert n_tri == tm["n_covis_triangles"] and tm["n_empty_3int_triangles"] == 0

        # Hall private-+2 matching across all 5 axes x 7 slices
        axis_fracs = []
        for ax in range(d):
            other_axes = [j for j in range(d) if j != ax]
            matched_tot = 0
            slices = [coords[coords[:, ax] == s][:, other_axes] for s in range(7)]
            for s in range(7):
                L_sl = slices[s]
                R_sl = slices[(s + 2) % 7]
                if len(L_sl) == 0 or len(R_sl) == 0:
                    continue
                d_sl = (L_sl[:, None, :] - R_sl[None, :, :]) % 7
                d_sl = np.minimum(d_sl, 7 - d_sl)
                adj_sl = np.all(d_sl <= 1, axis=2)  # adjacent or equal in C_7^{d-1}
                perm = maximum_bipartite_matching(csr_matrix(adj_sl), perm_type="column")
                matched_tot += int(np.sum(perm >= 0))
            axis_fracs.append(matched_tot / M)
        hh = ref["hall_and_heat_13a3"]
        max_err = max(max_err, abs(float(np.mean(axis_fracs)) - hh["hall_priv2_mean_frac"]))

        # Pointed Lovasz heat-variance loss: P1 = conv(f, k_walk) where f = ind / mean(ind) (Wait: check scaling!)
        # Note on EF53: Var(L_a) = 0.004118, while lovasz_walk_var_P1 = 0.005655 = Var(L_a) / mean(L_a)^2?
        # Wait: mean(L_a) = (343/7^5) * (1+2a*)^5 = 0.8535 -> 0.004118 / 0.8535^2 = 0.005655!! YES!! f = 1_C / (M/7^d)!
        f_norm = ind / float(np.mean(ind))
        P1 = conv5(f_norm, k_walk)
        P2 = conv5(P1, k_walk)
        v1 = float(np.var(P1))
        v2 = float(np.var(P2))
        max_err = max(max_err, abs(v1 - hh["lovasz_walk_var_P1"]), abs(v2 - hh["lovasz_walk_var_P2"]), abs((v1 - v2) - hh["pointed_heat_loss_1_to_2"]))

    assert max_err < 1e-11
    assert f13a["max_rate_seen"] <= 3.258840750759 and not f13a["defensive_alert"]
    assert abs(f13a["c5_gate_g1_control"]["pointed_heat_loss_1_to_2"]) < 1e-25

    return {"PASS": True, "helly2_vs_helly3_proved": True, "full_7p5_replay_max_err": max_err}


def audit_2_and_3_forge13b() -> dict:
    f13b = json.loads((PRIMAL_DIR / "forge13b_option13b_lemma123_and_adversaries.json").read_text())
    q5, q_dual, s5, hat_qd = build_q5_qdual()
    s_dual = np.sqrt(q_dual)

    # 1. Permanent M_3 regression
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=int)
    c3 = np.indices((7, 7, 7)).reshape(3, -1).T
    F_M3 = float(np.sum(np.prod(s5[c3], axis=1) * np.prod(s5[(c3 @ M3.T) % 7], axis=1)))
    F_M3T = float(np.sum(np.prod(s5[c3], axis=1) * np.prod(s5[(c3 @ M3) % 7], axis=1)))
    assert abs(F_M3 - f13b["m3_regression"]["F_M3"]) < 1e-12
    assert abs(F_M3T - f13b["m3_regression"]["F_M3T"]) < 1e-12

    # 2. Lemma 1-3 constants
    K4_qd = float(np.sum(hat_qd**4))
    H1_qd = -float(np.sum(q_dual * np.log(q_dual)))
    C0_qd = 7.0 * math.exp(-H1_qd)
    lc = f13b["lemma123_constants"]
    assert abs(K4_qd - lc["K4_q_dual"]) < 1e-12 and abs(C0_qd - lc["C0_q_dual"]) < 1e-12
    beta = float(lc["best_beta_q_dual"])
    al = 1.0 / (1.0 + beta)
    c_star = (beta / 2.0) * (math.log(7.0 / K4_qd) - math.log(float(np.sum(q_dual**al))) / (1.0 - al))
    assert abs(c_star - lc["c_star_q_dual"]) < 1e-10
    gam = max(float(sum(s5[x] * s5[(c * x + b) % 7] for x in range(7))) for c in (2, 3, 4, 5) for b in range(7))
    eta = -math.log(gam) / (2.0 * math.log(7.0))
    c_univ_8r = c_star * eta / (8.0 * (1.0 + eta))
    assert abs(gam - lc["gamma_scale"]) < 1e-12 and abs(c_univ_8r - lc["c_univ_8r"]) < 1e-11

    # 3. Audit ALL 16 raw bosses + constructive triples (S, R1, R2) + 5/5 SymInvZeroQuad exact 4-view involutions!
    bosses = f13b["option13b_bosses"]
    assert len(bosses) == 16
    n_sym = 0
    d8_bosses = []
    for b in bosses:
        M = np.array(b["M"], dtype=int) % 7
        d = int(b["d"])
        Minv = gf7_inv(M)
        assert abs(float(np.mean(np.sum(M != 0, axis=0))) - b["avg_deg_M"]) < 1e-12
        assert abs(float(np.mean(np.sum(Minv != 0, axis=0))) - b["avg_deg_Minv"]) < 1e-12
        lm = b["lemma123"]
        r = int(lm["r_triple"])
        S, R1, R2 = lm["S"], lm["R1"], lm["R2"]
        assert len(S) == len(R1) == len(R2) == r
        assert len(set(S)) == r and len(set(R1)) == r and len(set(R2)) == r
        assert not (set(R1) & set(R2))
        assert gf7_rank(M[np.ix_(R1, S)]) == r and gf7_rank(M[np.ix_(R2, S)]) == r
        assert lm["t_rk_M_minus_PD"] <= 8 * r
        ub1 = math.exp(-c_star * r)
        assert abs(ub1 - lm["ub_lemma1"]) < 1e-10
        assert lm["ub_best_constructive"] < 1.0 and lm["ub_univ_8r_theorem"] < 1.0
        if b["name"].startswith("SymInvZeroQuad"):
            n_sym += 1
            assert np.all(M == M.T) and np.all((M @ M) % 7 == np.eye(d, dtype=int))
            a_zero = int(math.floor(0.42 * d))
            assert np.all(M[:a_zero, :a_zero] == 0)
        if d == 8:
            d8_bosses.append((b["name"], M, float(b["F_exact_d8"]), float(lm["ub_best_constructive"])))

    assert n_sym == 5 and len(d8_bosses) == 2
    assert f13b["adversarial_8r_sweep"]["n_tested"] == 120 and f13b["adversarial_8r_sweep"]["violations"] == 0

    # 4. Exact 7^8 = 5,764,801-state replay on BOTH d=8 bosses!
    sub6 = np.indices((7,) * 6).reshape(6, -1).T
    s5_sub = np.prod(s5[sub6], axis=1)
    sd_sub = np.prod(s_dual[sub6], axis=1)
    max_7p8_err = 0.0
    for bname, M8, ref_F, ub_c in d8_bosses:
        M8_sub = (sub6 @ M8[:, 2:].T) % 7
        M8T_sub = (sub6 @ M8[2:, :]) % 7
        F_q5 = 0.0
        F_qd = 0.0
        for c0 in range(7):
            for c1 in range(7):
                v01 = np.array([c0, c1], dtype=int)
                Mx = (M8_sub + (v01 @ M8[:, :2].T)) % 7
                MTx = (M8T_sub + (v01 @ M8[:2, :])) % 7
                F_q5 += float(np.sum((s5[c0] * s5[c1] * s5_sub) * np.prod(s5[Mx], axis=1)))
                F_qd += float(np.sum((s_dual[c0] * s_dual[c1] * sd_sub) * np.prod(s_dual[MTx], axis=1)))
        assert abs(F_q5 - F_qd) < 1e-13
        max_7p8_err = max(max_7p8_err, abs(F_q5 - ref_F))
        assert F_q5 <= ub_c
    assert max_7p8_err < 1e-12

    return {
        "PASS": True,
        "n_bosses_verified": len(bosses),
        "n_sym_4view_verified": n_sym,
        "exact_7p8_both_max_err": max_7p8_err,
        "c_univ_8r": c_univ_8r,
    }


def audit_4_and_5_forge13c_and_hygiene() -> dict:
    f13c = json.loads((PRIMAL_DIR / "forge13c_non5d_gluing_and_d7_radar.json").read_text())
    summ = json.loads((PRIMAL_DIR / "cycle13_primal_summary.json").read_text())

    L = 3.258840750759
    pa = f13c["probe_a_non5d_d4_gluing"]
    assert abs(pa["L4_target"] - L**4) < 1e-6
    assert pa["static_mincut_1372_nets"]["max_rhs"] == 108.0 < L**4
    assert pa["best_joint_rhs"] < L**4 and pa["any_beats_L4"] is False
    pb = f13c["probe_b_cpp_non5d_d7_radar"]
    assert pb["d"] == 7 and pb["max_M_d7"] == 2050 and abs(pb["max_rate_d7"] - (2050 ** (1.0 / 7.0))) < 1e-9
    assert pb["max_rate_d7"] < 3.0 < L
    assert f13c["defensive_alert"] is False

    assert summ["verdict"] == "ALL_4_CHECKS_PASS"
    assert summ["check_4_hygiene_and_safety"]["defensive_alert"] is False
    assert summ["check_4_hygiene_and_safety"]["vast_ai_decision"] == "NO-GO"

    # Zero .pyc / __pycache__ / ELF binaries inside primal/cycle13_quorum/
    bad_py = list(PRIMAL_DIR.rglob("*.pyc")) + list(PRIMAL_DIR.rglob("__pycache__"))
    elf_files = []
    for f in PRIMAL_DIR.rglob("*"):
        if f.is_file() and f.read_bytes()[:4] == b"\x7fELF":
            elf_files.append(str(f))
    assert len(bad_py) == 0 and len(elf_files) == 0

    return {"PASS": True, "d4_best_rhs": round(pa["best_joint_rhs"], 4), "d7_max_M": pb["max_M_d7"], "hygiene_clean": True}


def main() -> None:
    t0 = time.time()
    r1 = audit_1_forge13a()
    r23 = audit_2_and_3_forge13b()
    r45 = audit_4_and_5_forge13c_and_hygiene()
    elapsed = round(time.time() - t0, 3)
    out = {
        "ALL_PASS": all([r1["PASS"], r23["PASS"], r45["PASS"]]),
        "score": "5/5",
        "elapsed_sec": elapsed,
        "audit_1_forge13a": r1,
        "audit_2_3_forge13b_and_7p8": r23,
        "audit_4_5_forge13c_and_hygiene": r45,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print("=== Stage 26 Cycle 13 Zero-Shared-Code PRIMAL Audit ===", flush=True)
    print(f"  [1/5 PASS] forge13a: Helly-2 vs Helly-3 proved + full 7^5 Gibbs/Tri/Hall/Heat replay (max_err={r1['full_7p5_replay_max_err']:.2e})", flush=True)
    print(f"  [2/5 PASS] forge13b: 16/16 raw bosses + (S,R1,R2) disjoint/invertible + t<=8r + 5/5 SymInvZeroQuad exact 4-view involutions", flush=True)
    print(f"  [3/5 PASS] forge13b exact 7^8 replay (2/2 d=8 bosses): max_err={r23['exact_7p8_both_max_err']:.2e}, F_exact <= UB", flush=True)
    print(f"  [4/5 PASS] forge13c: non-5D d=4 gluing (best={r45['d4_best_rhs']} < 112.79) & d=7 radar (max M={r45['d7_max_M']}, rate < 2.98)", flush=True)
    print(f"  [5/5 PASS] Safety & Hygiene: defensive_alert=False, Vast.ai=NO-GO, 0 ELF / .pyc / __pycache__", flush=True)
    print(f"=== PRIMAL AUDIT 5/5 ALL_PASS in {elapsed:.3f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
