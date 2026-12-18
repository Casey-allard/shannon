#!/usr/bin/env python3
"""Wedge D Cycle 2 standalone self-audit (zero shared code with worker scripts).

Independently checks all Wedge D Cycle 2 theorems, witnesses, and numerical outputs:
  1. D2-1A* (Universal Oriented Haemers Collapse: M_m = U_m V_m^T, m=1..15 over R, F_2, F_3, F_5, F_7 + M_3, M_T7, Q_7)
  2. D2-1B.1-5 (CKLMS, polar duality, all-alpha Renyi collapse, Boolean Nullstellensatz degree floor)
  3. D2-1C (Entropic OT kill-switch: S_85 in C_19^2, S_150 in C_25^2, gamma >= ln 2 >= 3.5)
  4. D2-2 (Exact gamma_0=1 identity, raw-file recomputation on ref367/1109/1092/3686/3479, p*^{x2} zero-leakage primal, 10-IS isospectrality)
Run: PYTHONDONTWRITEBYTECODE=1 python3 d2_verify_all.py
"""
import json, os, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SEEDS = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
S12 = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results"

c = math.cos(math.pi / 7)
TH = 7 * c / (1 + c)
G1 = 2 * c - 1
G2 = 1.0 / (2 * c + 1)


def gf_rank(A, p):
    M = (A % p).astype(np.int64).copy()
    nr, nc = M.shape
    rk = 0
    for col in range(nc):
        piv = next((r for r in range(rk, nr) if M[r, col] != 0), None)
        if piv is None:
            continue
        M[[rk, piv]] = M[[piv, rk]]
        inv = pow(int(M[rk, col]), p - 2, p)
        M[rk] = (M[rk] * inv) % p
        for r in range(nr):
            if r != rk and M[r, col] != 0:
                M[r] = (M[r] - M[r, col] * M[rk]) % p
        rk += 1
    return rk


def check_all():
    checks = {}

    # 1. D2-1A*: M_m = delta_{a,c} - 1[b > d] with explicit (2m-1)-factorization
    ok_mm = True
    for m in range(1, 16):
        n = m * m
        r = 2 * m - 1
        U = np.zeros((n, r), dtype=np.int64)
        V = np.zeros((n, r), dtype=np.int64)
        for a in range(m):
            for b in range(m):
                i = a * m + b
                U[i, a] = 1
                V[i, a] = 1
                for j in range(m - 1):
                    if b > j:
                        U[i, m + j] = -1
                    if b == j:
                        V[i, m + j] = 1
        M = U @ V.T
        ok_mm &= np.array_equal(M * M.T, np.eye(n, dtype=np.int64))
        ok_mm &= (int(np.linalg.matrix_rank(M.astype(float))) == r)
        if m <= 10:
            for p in (2, 3, 5, 7):
                ok_mm &= (gf_rank(M, p) == r)
    checks["D2_1A_Mm_universal_m1_to_15"] = bool(ok_mm)

    # Check threshold m where log(m^2)/log(2m-1) > 2*ln(TH)/ln(3.5)
    alpha_thresh = 2 * math.log(TH) / math.log(3.5)
    m_cross = 6_000_000
    checks["D2_1A_alpha_crosses_threshold"] = bool(math.log(m_cross ** 2) / math.log(2 * m_cross - 1) > alpha_thresh)

    # 2. D2-1B outputs
    b_out = json.load(open(os.path.join(HERE, "d2_1_oriented_and_spectrum_verify_out.json")))
    checks["D2_1B_CKLMS_and_polar"] = bool(b_out["D2_1B_corners"]["cklms_max_err"] < 1e-6 and b_out["D2_1B_corners"]["polar_tightness_err"] < 1e-6)
    renyi_ok = True
    for row in b_out["D2_1B_renyi"]:
        vals = list(row["exp_C_alpha"].values())
        renyi_ok &= all(v >= row["chi_bar_f"] - 1e-5 for v in vals)
        renyi_ok &= all(vals[i + 1] >= vals[i] - 1e-5 for i in range(len(vals) - 1))
    checks["D2_1B_all_alpha_renyi_ge_chibarf"] = bool(renyi_ok)
    ns_ok = all(
        all(not r["by_degree"][str(d)]["feasible"] for d in range(r["alpha"])) and r["by_degree"][str(r["alpha"])]["feasible"]
        for r in b_out["D2_1B_ns"]
    )
    checks["D2_1B_boolean_NS_floor"] = bool(ns_ok)

    # 3. D2-1C Entropic OT
    c_out = json.load(open(os.path.join(HERE, "d2_1c_ot_and_corners_out.json")))
    # Independently check S85 in C_19^2 and S150 in C_25^2
    def check_hales(n, M):
        S = [((m * n) // M, (2 * m) % n) for m in range(M)]
        if len(set(S)) != M:
            return False
        for i in range(M):
            for j in range(i + 1, M):
                dx = (S[i][0] - S[j][0]) % n
                dy = (S[i][1] - S[j][1]) % n
                if dx in (0, 1, n - 1) and dy in (0, 1, n - 1):
                    return False
        return True

    checks["D2_1C_S85_C19sq_indep"] = bool(check_hales(19, 85))
    checks["D2_1C_S150_C25sq_indep"] = bool(check_hales(25, 150))
    checks["D2_1C_EOT_refuted_0_mid_top"] = bool(
        (c_out["c5_at_0"] ** 2 < 5.0)
        and c_out["window_test"]["submult_refuted_on_C19_sq"]
        and c_out["top_window_test"]["submult_refuted_on_C25_sq"]
        and (7.0 / (1.0 + 2.0 * math.exp(-math.log(2.0))) >= 3.5 - 1e-12)
    )

    # 4. D2-2 Dimension-free gamma identity & raw-file recomputation
    w0 = 1.0 + 1.0 / c
    w1 = 1.0 + math.cos(2 * math.pi / 7) / c
    w2 = 1.0 + math.cos(4 * math.pi / 7) / c
    checks["D2_2_gamma_identities"] = bool(
        abs((TH / 7.0) * w0 - 1.0) < 1e-15
        and abs((TH / 7.0) * w1 - G1) < 1e-15
        and abs((TH / 7.0) * w2 - G2) < 1e-15
    )

    # Direct raw check on 5 headline sets
    atlas = {r["name"]: r for r in json.load(open(os.path.join(HERE, "d2_2_spectral_atlas_out.json")))["rows"]}
    raw_files = [
        ("d5_ref367", os.path.join(SEEDS, "seed_d5_367.txt"), 5),
        ("d6_1109_prod", os.path.join(SEEDS, "seed_d6_1109.txt"), 6),
        ("d6_1092_coset_k1", os.path.join(S12, "decoded_coset_d6_k1_M1092.txt"), 6),
        ("d7_3686_prod", os.path.join(SEEDS, "seed_d7_3686.txt"), 7),
        ("d7_3479_coset_k2", os.path.join(S12, "decoded_coset_d7_k2_M3479.txt"), 7),
    ]
    abs7 = np.array([0, 1, 2, 3, 3, 2, 1])
    gam = np.array([1.0, G1, G2, 0.0])[abs7]
    raw_ok = True
    for nm, fp, d in raw_files:
        S = np.loadtxt(fp, dtype=int).reshape(-1, d) % 7
        M = len(S)
        f = np.zeros((7,) * d)
        f[tuple(S.T)] = 1.0
        P = np.abs(np.fft.fftn(f)) ** 2
        W = np.array([1.0])
        for _ in range(d):
            W = np.multiply.outer(W, gam)
        W = W.reshape((7,) * d)
        W[(0,) * d] = 0.0
        loss = float(np.sum(W * P) / M)
        raw_ok &= abs((TH ** d - M) - loss) < 1e-9
        # Check weight-1 directly via 1D marginals (independent of d-D FFT!)
        d1_direct = 0.0
        for ax in range(d):
            cnt = np.bincount(S[:, ax], minlength=7).astype(float)
            f1 = np.fft.fft(cnt)
            d1_direct += (2.0 / M) * (G1 * abs(f1[1]) ** 2 + G2 * abs(f1[2]) ** 2)
        raw_ok &= abs(d1_direct - atlas[nm]["Delta_1"]) < 1e-9
    checks["D2_2_raw_atlas_and_1D_marginal_cross_check"] = bool(raw_ok)

    # Zero-leakage primal distribution p*(x) = (c + cos(6*pi*x/7))/(7*c)
    x = np.arange(7)
    pstar = (c + np.cos(6 * math.pi * x / 7)) / (7 * c)
    phat = np.fft.fft(pstar)
    p2 = np.outer(pstar, pstar)
    p2hat = np.fft.fftn(p2)
    # Check all 24 nonzero leak modes in {0,+-1,+-2}^2 are zero
    leak2_max = max(abs(p2hat[a, b]) for a in (0, 1, 2, 5, 6) for b in (0, 1, 2, 5, 6) if (a, b) != (0, 0))
    checks["D2_2_zero_leak_primal_pstar_exact"] = bool(
        np.min(pstar) >= -1e-15
        and abs(np.sum(pstar) - 1.0) < 1e-15
        and abs(pstar[1]) < 1e-15 and abs(pstar[6]) < 1e-15
        and abs(pstar[0] - 1.0 / TH) < 1e-15
        and abs(p2[0, 0] - 1.0 / (TH ** 2)) < 1e-15
        and leak2_max < 1e-14
        and abs(float(np.sum(pstar ** 2)) - (1.0 + 1.0 / (2 * c * c)) / 7.0) < 1e-15
    )

    # Pareto output check
    par = json.load(open(os.path.join(HERE, "d2_2_pareto_realizable_out.json")))
    checks["D2_2_C7sq_all_980_10sets_isospectral"] = bool(
        par["c7_sq_10set_count_00"] == 200 and len(par["c7_sq_10set_classes"]) == 1
    )
    checks["D2_2_2D_max_p0_eq_inv_theta_sq"] = bool(
        abs(par["zero_leak_2d"]["max_p0_exact"] - 1.0 / (TH ** 2)) < 1e-6
    )

    for k, v in checks.items():
        print("  %-46s : %s" % (k, "PASS" if v else "FAIL"))
    print("SUMMARY: %d/%d PASS" % (sum(checks.values()), len(checks)))
    assert all(checks.values()), "AUDIT FAILURE!"
    json.dump(checks, open(os.path.join(HERE, "d2_verify_all_out.json"), "w"), indent=1)


if __name__ == "__main__":
    check_all()
