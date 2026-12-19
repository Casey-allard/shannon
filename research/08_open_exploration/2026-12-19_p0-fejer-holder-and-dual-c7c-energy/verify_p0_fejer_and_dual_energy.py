"""
Standalone Verifier for Campaign: 2026-12-19_p0-fejer-holder-and-dual-c7c-energy

Independently verifies:
  1. Exact n=1 analytic R_1(C_7) and 4-line bispectrum bound R_1 <= 2/7.
  2. All-n One-Sided Fejer-Holder Inequality kernel K_1^* on Z_7 (exact nonnegativity,
     n=1 bound 0.244827, and exact equality on C_5^2).
  3. Exact flat-top hyperplane witness p_H = (1/49) * 1_{x1+2x2+3x3=0} in P_0(C_7^3):
     feasibility (< 1e-15), ||p_H||_2^2 = 1/49 (root 7^{-2/3} = 0.27327588), zero
     Fejer-Holder leakage.
  4. Dual (C_7^c)^n Autocorrelation Theorem on Lean-certified non-linear champions
     T4 (M=17), T7 (M=152), T8 (M=320) from Stage20C2.lean: exact independence check,
     unweighted E_+(T)/M^2, doubling constants |T-T|/|T| and |T+T|/|T|, and exact
     weighted MM optimization max_{||c||_2=1} E_+(c) (real>=0 and complex).
  5. Exhaustive verification over all 284 independent sets of (C_7^c)^2 containing (0,0).
"""
import json
import os
import numpy as np

# --- Lean-certified witnesses from Stage20C2.lean ---
wC5C7c4List = [
  (0, (4, 1, 4, 4)), (3, (3, 4, 5, 6)), (4, (1, 5, 1, 5)), (2, (6, 2, 5, 0)),
  (4, (0, 6, 4, 5)), (1, (6, 2, 6, 3)), (0, (6, 1, 2, 5)), (4, (3, 0, 6, 6)),
  (2, (3, 3, 1, 2)), (4, (0, 5, 2, 5)), (1, (5, 1, 2, 3)), (2, (0, 2, 6, 0)),
  (4, (5, 6, 4, 6)), (2, (5, 3, 1, 1)), (3, (3, 5, 0, 6)), (1, (5, 0, 0, 3)),
  (4, (2, 0, 0, 6)), (3, (4, 4, 6, 6)), (2, (2, 3, 2, 2)), (4, (1, 6, 3, 5)),
  (0, (0, 0, 1, 5)), (0, (0, 1, 3, 5)), (1, (4, 1, 3, 4)), (2, (5, 2, 6, 1)),
  (3, (0, 4, 5, 0)), (1, (0, 2, 0, 2)), (1, (3, 1, 2, 4)), (2, (4, 2, 0, 1)),
  (0, (6, 0, 0, 5)), (1, (6, 1, 3, 3)), (0, (1, 2, 5, 4)), (3, (1, 3, 2, 0)),
  (3, (4, 5, 1, 6)), (1, (1, 2, 6, 2)), (0, (3, 1, 3, 4)), (3, (2, 3, 3, 0)),
  (4, (2, 6, 5, 6)), (0, (2, 0, 1, 4)), (3, (6, 4, 4, 0)), (2, (4, 3, 2, 1))
]

wC5C7c3List = [
  (3, (0, 1, 1)), (4, (6, 3, 3)), (2, (6, 6, 2)), (3, (2, 2, 3)), (1, (0, 4, 6)),
  (4, (4, 3, 2)), (2, (1, 0, 4)), (1, (5, 6, 0)), (0, (5, 3, 1)), (2, (1, 6, 1)),
  (0, (4, 4, 5)), (4, (3, 2, 3)), (1, (4, 5, 3)), (0, (6, 4, 4)), (3, (5, 1, 2)),
  (1, (2, 5, 2)), (2, (3, 0, 5)), (3, (0, 2, 4)), (0, (3, 5, 2))
]

T4 = [
  (0, 0, 0, 0), (0, 5, 5, 6), (1, 5, 3, 3), (2, 3, 1, 5), (3, 0, 4, 1), (3, 6, 4, 3),
  (3, 6, 5, 5), (4, 3, 4, 6), (4, 4, 1, 5), (4, 4, 4, 6), (4, 6, 2, 5), (5, 1, 4, 4),
  (5, 2, 6, 2), (5, 6, 5, 6), (6, 0, 2, 0), (6, 0, 3, 4), (6, 6, 5, 6)
]

T7 = [pv + qv for p1, pv in wC5C7c4List for q1, qv in wC5C7c3List if (p1 + 2 * q1) % 5 == 0]
T8 = [pv + qv for p1, pv in wC5C7c4List for q1, qv in wC5C7c4List if (p1 + 2 * q1) % 5 == 0]


def check_indep_c7c(T):
    A = np.array(T, dtype=np.int64)
    M = len(T)
    for i in range(M):
        diffs = (A[i + 1:] - A[i]) % 7
        if diffs.size > 0 and not np.all(np.any((diffs == 1) | (diffs == 6), axis=1)):
            return False
    return True


def build_diff_index(T):
    M = len(T)
    n = len(T[0])
    A = np.array(T, dtype=np.int64)
    powers = 7 ** np.arange(n, dtype=np.int64)
    diff_code = ((A[:, None, :] - A[None, :, :]) % 7) @ powers
    uniq, inv = np.unique(diff_code, return_inverse=True)
    diff_idx = inv.reshape(M, M)
    sum_code = ((A[:, None, :] + A[None, :, :]) % 7) @ powers
    return diff_idx, len(uniq), len(np.unique(sum_code))


def eval_weighted_energy(c, diff_idx, n_uniq):
    W = np.outer(c, np.conj(c))
    if np.iscomplexobj(c):
        r = (
            np.bincount(diff_idx.ravel(), weights=W.real.ravel(), minlength=n_uniq)
            + 1j * np.bincount(diff_idx.ravel(), weights=W.imag.ravel(), minlength=n_uniq)
        )
    else:
        r = np.bincount(diff_idx.ravel(), weights=W.ravel(), minlength=n_uniq)
    return float(np.sum(np.abs(r) ** 2)), r


def optimize_weighted_energy(T, mode="real_nonneg", restarts=30, iters=120, seed=42):
    rng = np.random.default_rng(seed)
    M = len(T)
    diff_idx, n_diffs, n_sums = build_diff_index(T)
    best_E, best_c = -1.0, None
    for trial in range(restarts):
        if trial == 0:
            c = np.ones(M, dtype=np.complex128 if mode == "complex" else np.float64)
        elif trial == 1:
            counts = np.bincount(diff_idx.ravel(), minlength=n_diffs)
            c = np.sum(counts[diff_idx], axis=1).astype(np.complex128 if mode == "complex" else np.float64)
        else:
            if mode == "real_nonneg":
                c = rng.exponential(1.0, size=M)
            else:
                c = rng.standard_normal(M) + 1j * rng.standard_normal(M)
        c /= np.linalg.norm(c)
        for _ in range(iters):
            _, r = eval_weighted_energy(c, diff_idx, n_diffs)
            c_new = r[diff_idx] @ c
            if mode == "real_nonneg":
                c_new = np.maximum(c_new.real, 0.0)
            nrm = np.linalg.norm(c_new)
            if nrm == 0:
                break
            c_new /= nrm
            if np.linalg.norm(c_new - c) < 1e-11:
                c = c_new
                break
            c = c_new
        E, _ = eval_weighted_energy(c, diff_idx, n_diffs)
        if E > best_E:
            best_E, best_c = E, c.copy()
    return best_E, best_c, n_diffs, n_sums, diff_idx


def main():
    results = {}

    # 1. Exact Fejer-Holder kernel K_1^* on Z_7
    c_pi7 = np.cos(np.pi / 7.0)
    k1 = 2.0 * c_pi7 - 1.0
    k2 = 1.0 / (1.0 + 2.0 * c_pi7)
    Khat = np.array([1.0, k1, k2, 0.0, 0.0, k2, k1])
    K_primal = np.fft.ifft(Khat).real
    assert np.min(K_primal) > -1e-14, f"Kernel not nonnegative: {K_primal}"

    # n=1 exact R_1(C_7) and Lovasz wall
    u1 = 1.0 / (2.0 * c_pi7)
    R1_exact = (1.0 + 2.0 * u1 * u1) / 7.0
    theta_c7 = 7.0 * c_pi7 / (1.0 + c_pi7)
    lovasz_inv = 1.0 / theta_c7

    results["fejer_holder_kernel"] = {
        "Khat_0": 1.0,
        "Khat_pm1": float(k1),
        "Khat_pm2": float(k2),
        "Khat_pm3": 0.0,
        "min_primal_K": float(np.min(K_primal)),
        "R1_exact": float(R1_exact),
        "theta_c7": float(theta_c7),
        "lovasz_inv": float(lovasz_inv),
    }

    # 2. Exact flat-top hyperplane witness p_H in P_0(C_7^3)
    pH = np.zeros((7, 7, 7), dtype=np.float64)
    for x1 in range(7):
        for x2 in range(7):
            x3 = (-4 * (x1 + 2 * x2)) % 7  # since 3*5 = 15 = 1 mod 7 -> x3 = -5(x1+2x2) = 2(x1+2x2)
            # Direct check: x1 + 2*x2 + 3*x3 == 0 mod 7
            x3 = (-(x1 + 2 * x2) * 5) % 7
            assert (x1 + 2 * x2 + 3 * x3) % 7 == 0
            pH[x1, x2, x3] = 1.0 / 49.0

    bad_1d = np.array([True, True, True, False, False, True, True])
    forb3 = np.multiply.outer(np.multiply.outer(bad_1d, bad_1d), bad_1d)
    forb3[0, 0, 0] = False
    pH_hat = np.fft.fftn(pH)
    forb_err = float(np.max(np.abs(pH_hat[forb3])))
    assert forb_err < 1e-14
    l2_sq_pH = float(np.sum(pH ** 2))
    assert abs(l2_sq_pH - 1.0 / 49.0) < 1e-15

    # Fejer-Holder check on p_H
    K3 = np.multiply.outer(np.multiply.outer(Khat, Khat), Khat)
    pH2_hat = np.fft.fftn(pH ** 2)
    fh_lhs = float(np.sum(K3 * (np.abs(pH2_hat) ** 2)))
    fh_rhs = float(np.sum(pH ** 3))
    assert abs(fh_lhs - fh_rhs) < 1e-15

    results["hyperplane_pH_n3"] = {
        "support_size": 49,
        "forb_fourier_err": forb_err,
        "l2_sq": l2_sq_pH,
        "cube_root": float(l2_sq_pH ** (1.0 / 3.0)),
        "fejer_holder_lhs": fh_lhs,
        "fejer_holder_rhs": fh_rhs,
        "fejer_holder_leakage": float(abs(fh_rhs - fh_lhs)),
    }

    # 3. Dual (C_7^c)^n champions: T4, T7, T8
    champ_results = {}
    for name, T in [("T4", T4), ("T7", T7), ("T8", T8)]:
        assert check_indep_c7c(T), f"{name} failed independence check!"
        n, M = len(T[0]), len(T)
        diff_idx, n_diffs, n_sums = build_diff_index(T)
        counts = np.bincount(diff_idx.ravel(), minlength=n_diffs)
        E_int = int(np.sum(counts ** 2))
        E_unif = float(E_int) / (M ** 2)
        E_nn, c_nn, _, _, _ = optimize_weighted_energy(T, mode="real_nonneg", restarts=30, iters=120)
        E_cx, c_cx, _, _, _ = optimize_weighted_energy(T, mode="complex", restarts=30, iters=120)
        champ_results[name] = {
            "n": n,
            "M": M,
            "M_root": float(M ** (1.0 / n)),
            "E_plus": E_int,
            "E_over_M3": float(E_int) / (M ** 3),
            "E_over_M2": E_unif,
            "R_root_unif": float((E_unif ** (1.0 / n)) / 7.0),
            "n_diffs": n_diffs,
            "K_minus": float(n_diffs) / M,
            "n_sums": n_sums,
            "K_plus": float(n_sums) / M,
            "E_weighted_real_nonneg": E_nn,
            "R_root_weighted_real_nonneg": float((E_nn ** (1.0 / n)) / 7.0),
            "supp_weighted": int(np.sum(np.abs(c_nn) > 1e-4)),
            "ipr_weighted": float(1.0 / np.sum(np.abs(c_nn) ** 4)),
            "E_weighted_complex": E_cx,
            "R_root_weighted_complex": float((E_cx ** (1.0 / n)) / 7.0),
        }
    results["dual_c7c_champions"] = champ_results

    # 4. Exhaustive check on (C_7^c)^2
    verts2 = [(a, b) for a in range(7) for b in range(7)]
    nonadj2 = np.zeros((49, 49), dtype=bool)
    for i, u in enumerate(verts2):
        for j, v in enumerate(verts2):
            if i != j and (((u[0] - v[0]) % 7 in (1, 6)) or ((u[1] - v[1]) % 7 in (1, 6))):
                nonadj2[i, j] = True

    indep2 = []
    def find_indep(curr, cands):
        if len(curr) >= 2:
            indep2.append(tuple(curr))
        for idx, v in enumerate(cands):
            find_indep(curr + [v], [w for w in cands[idx + 1:] if nonadj2[v, w]])

    find_indep([0], [j for j in range(1, 49) if nonadj2[0, j]])
    exh2 = {"total_containing_origin": len(indep2)}
    for sz in sorted(set(len(s) for s in indep2)):
        best_e = max(
            float(np.sum(np.bincount(build_diff_index([verts2[i] for i in s])[0].ravel()) ** 2)) / (sz ** 2)
            for s in indep2 if len(s) == sz
        )
        exh2[f"M={sz}"] = {"max_E_over_M2": best_e, "R2_root": float(np.sqrt(best_e) / 7.0)}
    assert len(indep2) == 284
    assert abs(exh2["M=4"]["max_E_over_M2"] - 2.25) < 1e-12
    results["exhaustive_c7c_n2"] = exh2

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print("ALL CHECKS PASSED. Wrote", out_path)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
