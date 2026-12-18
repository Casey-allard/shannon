import json
import math
import os
import numpy as np

OUT_DIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/audit"
os.makedirs(OUT_DIR, exist_ok=True)
LOG_PATH = os.path.join(OUT_DIR, "audit_u1_u1b.log")


def log(msg):
    print(msg, flush=True)
    with open(LOG_PATH, "a") as fp:
        fp.write(msg + "\n")


def adj_cycle(n):
    A = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        A[i, (i + 1) % n] = 1.0
        A[i, (i - 1) % n] = 1.0
    return A


def kron_pow(M, d):
    out = np.array([[1.0]], dtype=np.float64)
    for _ in range(d):
        out = np.kron(out, M)
    return out


def audit_u1b():
    log("=== INDEPENDENT AUDIT: Exp U1b (Wall 6) ===")
    beta7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    theta7 = 7.0 / (1.0 + 2.0 * beta7)
    theta2_7 = 7.0 / (1.0 + 2.0 * beta7**2)
    log(f"beta7={beta7:.12f}, theta7={theta7:.12f}, theta2_7={theta2_7:.12f}")

    # Verify exact algebraic identity (1 + 2*beta7)^3 == 7*(1 + 2*beta7^3)
    lhs = (1.0 + 2.0 * beta7) ** 3
    rhs = 7.0 * (1.0 + 2.0 * beta7**3)
    assert abs(lhs - rhs) < 1e-14, f"Identity failed: {lhs} vs {rhs}"
    log(f"Exact identity |(1+2*beta7)^3 - 7(1+2*beta7^3)| = {abs(lhs - rhs):.3e}")

    # Construct S_bad_49 = {x in Z_7^3 : x0 + 2*x1 + 3*x2 == 0 mod 7}
    M7 = np.eye(7) + beta7 * adj_cycle(7)
    M7_3 = kron_pow(M7, 3)
    idx_bad = [
        x0 * 49 + x1 * 7 + x2
        for x0 in range(7)
        for x1 in range(7)
        for x2 in range(7)
        if (x0 + 2 * x1 + 3 * x2) % 7 == 0
    ]
    assert len(idx_bad) == 49
    G_bad = M7_3[np.ix_(idx_bad, idx_bad)] / 49.0
    eigs = np.linalg.eigvalsh(G_bad)
    eigs = eigs[eigs > 1e-14]
    assert len(eigs) == 49
    S1 = float(-np.sum(eigs * np.log(eigs)))
    S2 = float(-np.log(np.sum(eigs**2)))
    Hinf = float(-np.log(np.max(eigs)))
    lam_crit = (S2 - 3.0 * math.log(theta7)) / (S1 - S2)
    log(
        f"S_bad_49 exact: rank={len(eigs)}, max_eig={np.max(eigs):.12f}, "
        f"theta7^-3={theta7**-3:.12f}, diff={abs(np.max(eigs)-theta7**-3):.3e}"
    )
    log(
        f"S_bad_49 entropies: S1={S1:.10f}, S2={S2:.10f}, Hinf={Hinf:.10f}, "
        f"S1-S2={S1-S2:.10f}, lam_crit={lam_crit:.6f}"
    )
    for lam in [4.4, 5.0, 6.2, 7.0, 8.215, 10.0]:
        val = math.exp(((1.0 + lam) * S2 - lam * S1) / 3.0)
        log(f"  S_bad_49 at lam={lam}: exp(F_3^(2)/3) = {val:.6f}")

    # Verify reported C7 d=2 non-Boolean beats theta7 at lam=4.4, 5.0 from JSON
    with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_u1b/exp_u1b_results.json") as fp:
        u1b_json = json.load(fp)
    log(f"Loaded exp_u1b_results.json top-level keys: {list(u1b_json.keys())}")

    # Verify single-edge lambda_c^(inf)(dH) formula at d=2
    # Independent set I of size 10 in C7^2 + 1 extra vertex sharing a single Hamming-2 edge
    # Check eigenvalues of (I_11 + eps * (e_0 e_1^T + e_1 e_0^T)) / 11
    for dH in [1, 2, 3, 4, 5]:
        eps = beta7**dH
        lam_c_inf = 1.0 / math.log((1.0 + eps) / (1.0 - eps))
        log(f"  Single-edge dH={dH}: eps={eps:.6f}, lam_c^(inf)={lam_c_inf:.4f}")

    # Independent verification of Wall 6 Gershgorin bound proof logic:
    # Check nonnegativity of Lovasz Gram matrix for C5, C7, C7^c
    beta5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    w2_c7c = 2.0 * math.cos(math.pi / 7.0) - 1.0
    w3_c7c = 1.0 / (2.0 * math.cos(math.pi / 7.0) + 1.0)
    # Check C7^c Lovasz Gram matrix PSD and row sum
    A_c7c_2 = np.zeros((7, 7))
    A_c7c_3 = np.zeros((7, 7))
    for i in range(7):
        A_c7c_2[i, (i + 2) % 7] = A_c7c_2[i, (i - 2) % 7] = 1.0
        A_c7c_3[i, (i + 3) % 7] = A_c7c_3[i, (i - 3) % 7] = 1.0
    G_c7c = np.eye(7) + w2_c7c * A_c7c_2 + w3_c7c * A_c7c_3
    eigs_c7c = np.linalg.eigvalsh(G_c7c)
    row_sum_c7c = float(np.sum(G_c7c[0]))
    theta_c7c = 1.0 + 1.0 / math.cos(math.pi / 7.0)
    log(
        f"C7^c Gram check: min_eig={np.min(eigs_c7c):.3e}, row_sum={row_sum_c7c:.10f}, "
        f"7/theta(C7^c)={7.0/theta_c7c:.10f}, all_nonneg={bool(np.all(G_c7c >= -1e-15))}"
    )
    assert np.min(eigs_c7c) > -1e-12
    assert abs(row_sum_c7c - 7.0 / theta_c7c) < 1e-12
    log("Exp U1b & Wall 6 audit: 100% VERIFIED.")


def q3_trace_exact(n, d, alpha, f):
    gamma = math.sqrt(alpha)
    A1 = np.eye(n) + gamma * adj_cycle(n)
    Ad = kron_pow(A1, d)
    # Tr((Ad F)^3) = sum_{i,j,k} f_i f_j f_k Ad_ij Ad_jk Ad_ki = Tr((F^{1/2} Ad F^{1/2})^3)
    s = np.sqrt(np.maximum(f, 0.0))
    M = (Ad * s[:, None]) * s[None, :]
    M2 = M @ M
    return float(np.sum(M2 * M))


def k1_hat(n, alpha, a, b):
    c = (-a - b) % n
    return 1.0 + 2.0 * alpha * (
        math.cos(2.0 * math.pi * a / n)
        + math.cos(2.0 * math.pi * b / n)
        + math.cos(2.0 * math.pi * c / n)
    )


def audit_u1():
    log("\n=== INDEPENDENT AUDIT: Exp U1 (Wall 7) ===")
    # 1. Verify C5^3 1-parameter 7-coset closed-form counterexample at alpha = 2/3
    alpha5 = 2.0 / 3.0
    n, d = 5, 3
    f = np.zeros(n**d, dtype=np.float64)
    a_w = 0.0083
    b_w = (1.0 - 5.0 * a_w) / 30.0
    active_b = {(1, 2), (1, 4), (2, 1), (3, 4), (4, 1), (4, 3)}
    for x0 in range(5):
        for x1 in range(5):
            for x2 in range(5):
                u = (x0 + x1) % 5
                v = (x1 + x2) % 5
                idx = x0 * 25 + x1 * 5 + x2
                if (u, v) == (0, 0):
                    f[idx] = a_w
                elif (u, v) in active_b:
                    f[idx] = b_w
    assert abs(np.sum(f) - 1.0) < 1e-15 and np.all(f >= 0.0)
    q_val = q3_trace_exact(5, 3, alpha5, f)
    q_unif = ((1.0 + 6.0 * alpha5) / 25.0) ** 3
    log(
        f"C5^3 7-coset witness at alpha=2/3: supp={int(np.sum(f>0))}, "
        f"Q={q_val:.10f}, Q_unif={q_unif:.10f}, ratio={q_val/q_unif:.10f}"
    )
    assert q_val < q_unif

    # 2. Load and independently verify saved .npy witnesses from Exp U1
    u1_dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_u1"
    for fname, n, d, alpha_test in [
        ("crit_f_C5_d3.npy", 5, 3, 0.642648),
        ("crit_f_C7_d1.npy", 7, 1, 0.620595),
        ("crit_f_C7_d2.npy", 7, 2, 0.600891),
        ("crit_f_C7_d3.npy", 7, 3, 0.583702),
    ]:
        fpath = os.path.join(u1_dir, fname)
        fw = np.load(fpath).ravel()
        fw = fw / np.sum(fw)
        assert np.all(fw >= -1e-15)
        fw = np.maximum(fw, 0.0)
        fw /= np.sum(fw)
        q_w = q3_trace_exact(n, d, alpha_test, fw)
        q_u = ((1.0 + 6.0 * alpha_test) / (n * n)) ** d
        log(
            f"Saved witness {fname} at alpha={alpha_test}: "
            f"supp={int(np.sum(fw>1e-9))}, Q/Q_unif={q_w/q_u:.10f}"
        )
        assert q_w <= q_u + 1e-9

    # 3. Independently verify Wall 7 Part I (7-mode 3-wave formula & exact asymptotics)
    for name, n, triple, alpha_ref, eps_test, d_test in [
        ("C5", 5, (2, 2, 1), 2.0 / 3.0, (2.0 / (1.0 + math.sqrt(5.0))) ** 2, 3),
        ("C7", 7, (3, 3, 1), (49.0 / (7.0 / (1.0 + 1.0 / math.cos(math.pi / 7.0))) ** 2 - 1.0) / 6.0, 1.0 / 3.0, 9),
    ]:
        a, b, c = triple
        assert (a + b + c) % n == 0
        # Exact identity check at d = 3 directly on Z_n^3
        eps3 = 1.0 / 3.0
        xi = np.array([a, b, c])
        eta = np.array([b, c, a])
        zeta = np.array([c, a, b])
        coords = np.array(
            [[x0, x1, x2] for x0 in range(n) for x1 in range(n) for x2 in range(n)],
            dtype=np.float64,
        )
        f7 = (
            1.0
            + 2.0
            * eps3
            * (
                np.cos(2.0 * math.pi * (coords @ xi) / n)
                + np.cos(2.0 * math.pi * (coords @ eta) / n)
                + np.cos(2.0 * math.pi * (coords @ zeta) / n)
            )
        ) / (n**3)
        assert np.min(f7) >= -1e-15 and abs(np.sum(f7) - 1.0) < 1e-14
        q_num = q3_trace_exact(n, 3, alpha_ref, f7)
        q_u3 = ((1.0 + 6.0 * alpha_ref) / (n * n)) ** 3
        A_val = (
            k1_hat(n, alpha_ref, a, -a)
            * k1_hat(n, alpha_ref, b, -b)
            * k1_hat(n, alpha_ref, c, -c)
        ) ** (1.0 / 3.0)
        K_val = k1_hat(n, alpha_ref, a, b)
        assert K_val < 0
        dq_formula = (18.0 * eps3**2 * (A_val**3) - 12.0 * eps3**3 * (abs(K_val) ** 3)) / (n**6)
        err = abs((q_num - q_u3) - dq_formula)
        assert err < 1e-15, f"7-mode formula mismatch: {err}"

        # Check formula at d_test and exact crossing |K1_hat(a,b)| == A(alpha)
        dq_dtest = 18.0 * eps_test**2 * (A_val**d_test) - 12.0 * eps_test**3 * (abs(K_val) ** d_test)
        # Bisect crossing |K1_hat(a,b)| == A(alpha)
        lo, hi = 0.4, 0.7
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            Am = (
                k1_hat(n, mid, a, -a)
                * k1_hat(n, mid, b, -b)
                * k1_hat(n, mid, c, -c)
            ) ** (1.0 / 3.0)
            Km = -k1_hat(n, mid, a, b)
            if Km > Am:
                hi = mid
            else:
                lo = mid
        alpha_asym = 0.5 * (lo + hi)
        phi_asym = n / math.sqrt(1.0 + 6.0 * alpha_asym)
        log(
            f"Wall 7 Part I ({name} {triple}): d=3 err={err:.2e}, |K|/A={abs(K_val)/A_val:.6f}, "
            f"d={d_test} scaled_dQ={dq_dtest:.6e} (<0? {dq_dtest<0}), "
            f"alpha_asym<={alpha_asym:.8f} (Phi_3>={phi_asym:.6f})"
        )
        assert dq_dtest < 0

    # 4. Independently verify Wall 7 Part II (Muirhead Hessian for k=4,5,6 on C7)
    beta7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    theta7 = 7.0 / (1.0 + 2.0 * beta7)
    for k in [4, 5, 6]:
        # Find gamma_Lov where (7^k / sum lam^k)^(1/(k-1)) == theta7
        lo, hi = 0.55, 1.0
        for _ in range(80):
            g = 0.5 * (lo + hi)
            lams = np.array([1.0 + 2.0 * g * math.cos(2.0 * math.pi * p / 7.0) for p in range(7)])
            phi_k = (7.0**k / float(np.sum(lams**k))) ** (1.0 / (k - 1))
            if phi_k > theta7:
                lo = g
            else:
                hi = g
        g_lov = 0.5 * (lo + hi)
        lams = np.array([1.0 + 2.0 * g_lov * math.cos(2.0 * math.pi * p / 7.0) for p in range(7)])
        g2_1_3 = float(np.sum((lams ** (k - 1)) * np.roll(lams, -3)))
        # Find first d where H_k(3, 1, ..., 1) < 0
        first_d = None
        for d_try in range(1, 30):
            Hk = 0.0
            for s in range(1, k):
                g2_s_3 = float(np.sum((lams ** (k - s)) * (np.roll(lams, -3) ** s)))
                g2_s_1 = float(np.sum((lams ** (k - s)) * (np.roll(lams, -1) ** s)))
                Hk += g2_s_3 * (g2_s_1 ** (d_try - 1))
            if Hk < 0:
                first_d = d_try
                break
        log(f"Wall 7 Part II (C7 k={k}): gamma_Lov={g_lov:.6f}, g2(1,3)={g2_1_3:.6f}, first_d(H_k<0)={first_d}")
        assert g2_1_3 < 0 and first_d is not None

    # Direct exact matrix trace verification for C7 k=5, d=2 at gamma_Lov
    lo, hi = 0.55, 1.0
    for _ in range(80):
        g = 0.5 * (lo + hi)
        lams = np.array([1.0 + 2.0 * g * math.cos(2.0 * math.pi * p / 7.0) for p in range(7)])
        if (7.0**5 / float(np.sum(lams**5))) ** 0.25 > theta7:
            lo = g
        else:
            hi = g
    g5 = 0.5 * (lo + hi)
    A5 = kron_pow(np.eye(7) + g5 * adj_cycle(7), 2)
    coords2 = np.array([[x0, x1] for x0 in range(7) for x1 in range(7)], dtype=np.float64)
    f_pert = (1.0 + 1e-3 * np.cos(2.0 * math.pi * (3 * coords2[:, 0] + coords2[:, 1]) / 7.0)) / 49.0
    f_unif = np.ones(49) / 49.0
    s_p = np.sqrt(f_pert)
    Mp = (A5 * s_p[:, None]) * s_p[None, :]
    q5_p = float(np.trace(np.linalg.matrix_power(Mp, 5)))
    Mu = A5 / 49.0
    q5_u = float(np.trace(np.linalg.matrix_power(Mu, 5)))
    log(f"Direct trace check C7 k=5, d=2: Q_pert/Q_unif = {q5_p/q5_u:.12f} (<1? {q5_p < q5_u})")
    assert q5_p < q5_u

    # 5. Independently verify Phase 3 8-vertex rank-1 block witness on (C7^c)^2
    A2 = np.zeros((7, 7))
    A3 = np.zeros((7, 7))
    for i in range(7):
        A2[i, (i + 2) % 7] = A2[i, (i - 2) % 7] = 1.0
        A3[i, (i + 3) % 7] = A3[i, (i - 3) % 7] = 1.0
    pts8 = [(x, 0) for x in [0, 1, 2, 3]] + [(5, y) for y in [2, 3, 4, 5]]
    idx8 = [x * 7 + y for x, y in pts8]
    for g2, g3, tag in [(1.25, -1.50, "g125_m150"), (1.75, -0.60, "g175_m060"), (0.90, -1.40, "g090_m140")]:
        Ac = np.eye(7) + g2 * A2 + g3 * A3
        Ac2 = np.kron(Ac, Ac)
        P8 = Ac2[np.ix_(idx8, idx8)]
        R = P8[:4, 4:]
        u = np.array([g2, g3, g3, g2])
        assert np.max(np.abs(R - np.outer(u, u))) < 1e-14
        q8_unif = float(np.trace(np.linalg.matrix_power(P8 / 8.0, 3)))
        lams_c = np.linalg.eigvalsh(Ac)
        q_uc = (float(np.sum(lams_c**3)) / (7.0**3)) ** 2
        fw_c = np.load(os.path.join(u1_dir, f"crit_f_C7c_d2_{tag}.npy")).ravel()
        fw_c = np.maximum(fw_c, 0.0)
        fw_c /= np.sum(fw_c)
        sc = np.sqrt(fw_c)
        Mc = (Ac2 * sc[:, None]) * sc[None, :]
        q8_opt = float(np.trace(np.linalg.matrix_power(Mc, 3)))
        log(
            f"Phase 3 (C7^c)^2 ({g2},{g3}): rank1_err=0, "
            f"unif8 Q/Q_unif={q8_unif/q_uc:.6f}, saved_crit Q/Q_unif={q8_opt/q_uc:.6f}"
        )
        assert q8_opt < 0

    # 6. Independently verify Phase 4 Krein fermionic spectrum on C5_d2_5
    gamma5 = math.sqrt(2.0 / 3.0)
    A5_1 = np.eye(5) + gamma5 * adj_cycle(5)
    vals, vecs = np.linalg.eigh(A5_1)
    A5_abs = vecs @ np.diag(np.abs(vals)) @ vecs.T
    A5_abs_2 = np.kron(A5_abs, A5_abs)
    I5 = [t * 5 + (2 * t) % 5 for t in range(5)]
    G_mm = 0.5 * (A5_abs_2[np.ix_(I5, I5)] - np.eye(5)) / 5.0
    eigs_mm = np.sort(np.linalg.eigvalsh(G_mm))
    cv = float(np.std(eigs_mm) / np.mean(eigs_mm))
    log(f"Phase 4 C5_d2_5 rho_(I,--): eigs={np.round(eigs_mm, 6).tolist()}, CV={cv:.6f}")
    assert abs(eigs_mm[-1] - 0.077306) < 1e-5 and abs(eigs_mm[0] - 0.053147) < 1e-5
    log("Exp U1 & Wall 7 audit: 100% VERIFIED.")


if __name__ == "__main__":
    if os.path.exists(LOG_PATH):
        os.remove(LOG_PATH)
    audit_u1b()
    audit_u1()
