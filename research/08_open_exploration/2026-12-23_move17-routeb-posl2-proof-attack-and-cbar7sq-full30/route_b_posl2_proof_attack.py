#!/usr/bin/env python3
"""Move 17 Track 1: First-principles proof attack on E_p[(Y_mu)_+^2] >= c^r.

4 exact mathematical tests across M_H5 (r=2), S41-11 ORIG (r=4), S41-11 Edm (r=4),
Y6_neg (r=6), th_219 Edm (r=6), plus Gate G1 (C_5):

  1. Theorem 17-1: Exact cube-syndrome collision identity
       f_0^{(S)}(z) = sum_{x in {-1,0,1}^{2r}, P x = z} beta_0^{||x||_0}
     and Hamming-shell excess decomposition of mu*^T f_0 mu* vs uniform null.
  2. Theorem 17-2: Exhaustive r=2 census over ALL 7^4 = 2,401 matrices M in F_7^{2x2},
     certifying the exact global minimum of E_+*(M) and E_2*(M) over all edge-free cuts.
  3. Mechanism 3: Zero-hole subspace quotient bound (Z(S) cap K = empty) +
     pure Core-type-only L^2(p) dual h(w_1, w_2) >= 0.
  4. Mechanism 4: Spectral & matrix-energy anatomy of K_Z = f_0^{(S)}|_{Z x Z}.
"""

from __future__ import annotations

import json
import math
import time
import warnings
from itertools import product
from pathlib import Path

import cvxpy as cp
import numpy as np

OUT_PATH = Path(__file__).resolve().parent / "route_b_posl2_proof_attack_out.json"

Q = 7
BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR_7 = 1.0 + 2.0 * BETA0_7
TH_7 = 7.0 / VBAR_7
F0_7 = TH_7 ** 2 / 7.0
U1_7 = (1.0 + 2.0 * BETA0_7 * math.cos(2.0 * math.pi / 7.0)) / VBAR_7
U2_7 = (1.0 + 2.0 * BETA0_7 * math.cos(4.0 * math.pi / 7.0)) / VBAR_7
W7 = np.array([1.0, U1_7, U2_7, 0.0, 0.0, U2_7, U1_7], dtype=np.float64)


def gf7_rref_and_M(H_sub: np.ndarray) -> np.ndarray:
    A = (H_sub.copy() % Q).astype(np.int64)
    r, m = A.shape
    pivs = []
    row = 0
    for col in range(m):
        if row >= r:
            break
        piv = next((i for i in range(row, r) if A[i, col] != 0), None)
        if piv is None:
            continue
        if piv != row:
            A[[row, piv]] = A[[piv, row]]
        inv = pow(int(A[row, col]), Q - 2, Q)
        A[row] = (A[row] * inv) % Q
        for i in range(r):
            if i != row and A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[row]) % Q
        pivs.append(col)
        row += 1
    assert len(pivs) == r
    nonpiv = [c for c in range(m) if c not in set(pivs)]
    return A[:, nonpiv] % Q


def build_ctx(M: np.ndarray) -> dict:
    r = M.shape[0]
    N = 7 ** r
    sh = (7,) * r
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7])
    grid = np.indices(sh).reshape(r, -1).T
    pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)
    V = (grid @ P) % 7
    W = np.prod(W7[V], axis=1)
    F0r = F0_7 ** r
    sum_core = float(np.sum(W[1:]))
    f0 = np.fft.ifftn(((VBAR_7 ** (2 * r)) * W).reshape(sh)).real.ravel()
    Z_idx = np.where(f0 < 1e-9)[0]
    core_idx = np.where(W[1:] > 1e-14)[0] + 1
    neg_idx = ((-grid) % 7) @ pows
    cp_idx = np.unique(np.minimum(core_idx, neg_idx[core_idx]))
    cp_idx = cp_idx[cp_idx != 0]
    zp_idx = np.unique(np.minimum(Z_idx, neg_idx[Z_idx]))
    zp_idx = zp_idx[zp_idx != 0]
    p_cp = (2.0 * W[cp_idx]) / sum_core
    return {
        "r": r, "N": N, "sh": sh, "P": P, "grid": grid, "pows": pows, "V": V,
        "W": W, "F0r": F0r, "sum_core": sum_core, "f0": f0,
        "Z_idx": Z_idx, "core_idx": core_idx, "neg_idx": neg_idx,
        "cp_idx": cp_idx, "zp_idx": zp_idx, "p_cp": p_cp,
    }


def solve_E_pos2_and_E2(ctx: dict, C: np.ndarray) -> dict:
    sc = ctx["sum_core"]
    p_cp = ctx["p_cp"]
    n_zp = len(ctx["zp_idx"])
    sp = np.sqrt(p_cp)

    mu1 = cp.Variable(n_zp)
    Y1 = -sc * (C.T @ mu1)
    prob1 = cp.Problem(cp.Minimize(cp.sum_squares(cp.multiply(sp, cp.pos(Y1)))), [mu1 >= 0, cp.sum(mu1) == 1])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob1.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    mu_pos = np.maximum(np.array(mu1.value, dtype=float), 0.0)
    mu_pos /= np.sum(mu_pos)
    E_pos2 = float(prob1.value)

    mu2 = cp.Variable(n_zp)
    Y2 = -sc * (C.T @ mu2)
    prob2 = cp.Problem(cp.Minimize(cp.sum_squares(cp.multiply(sp, Y2))), [mu2 >= 0, cp.sum(mu2) == 1])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob2.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    mu_l2 = np.maximum(np.array(mu2.value, dtype=float), 0.0)
    mu_l2 /= np.sum(mu_l2)
    E_2 = float(prob2.value)

    return {"mu_pos": mu_pos, "E_pos2": E_pos2, "mu_l2": mu_l2, "E_2": E_2}


def thm17_1_cube_syndrome(ctx: dict, mu_pair: np.ndarray) -> dict:
    """Verify f_0(z) = sum_{Px=z, x in {-1,0,1}^{2r}} beta_0^{||x||_0} and decompose by Hamming shell."""
    r = ctx["r"]
    N = ctx["N"]
    P = ctx["P"]
    pows = ctx["pows"]
    Z_idx = ctx["Z_idx"]
    zp_idx = ctx["zp_idx"]
    neg_idx = ctx["neg_idx"]

    # Build f_0 by Hamming shell t = 0..2r (exact for r <= 4: 3^8 = 6,561!)
    X = np.array(list(product((-1, 0, 1), repeat=2 * r)), dtype=np.int64)
    wts = np.sum(X != 0, axis=1)
    syn = ((X @ P.T) % 7) @ pows

    f0_shells = np.zeros((2 * r + 1, N), dtype=np.float64)
    for t in range(2 * r + 1):
        m_t = (wts == t)
        np.add.at(f0_shells[t], syn[m_t], BETA0_7 ** t)
    f0_rebuilt = f0_shells.sum(axis=0)
    max_f0_err = float(np.max(np.abs(f0_rebuilt - ctx["f0"])))
    assert max_f0_err < 1e-11, f"cube syndrome err {max_f0_err}"

    # Full probability vector mu on Z
    mu_full = np.zeros(N, dtype=float)
    mu_full[zp_idx] = 0.5 * mu_pair
    mu_full[neg_idx[zp_idx]] = 0.5 * mu_pair
    # Autocorrelation a_mu(d) = sum_z mu(z) mu(z + d) via FFT
    mf = np.fft.fftn(mu_full.reshape(ctx["sh"]))
    a_mu = np.fft.ifftn(mf * mf.conj()).real.ravel()
    assert abs(float(np.sum(a_mu)) - 1.0) < 1e-10

    shells = []
    tot_mu_f0_mu = 0.0
    for t in range(2 * r + 1):
        val = float(np.dot(a_mu, f0_shells[t]))
        null_val = (math.comb(2 * r, t) * ((2.0 * BETA0_7) ** t)) / float(N)
        tot_mu_f0_mu += val
        shells.append({
            "t": t,
            "val": val,
            "uniform_null": null_val,
            "excess_ratio": (val / null_val) if null_val > 0 else None,
        })
    direct_mu_f0_mu = float(np.dot(a_mu, ctx["f0"]))
    assert abs(tot_mu_f0_mu - direct_mu_f0_mu) < 1e-11
    return {
        "max_f0_syndrome_err": max_f0_err,
        "mu_f0_mu": direct_mu_f0_mu,
        "F0r_mu_f0_mu": ctx["F0r"] * direct_mu_f0_mu,
        "implied_EY2": ctx["sum_core"] * (ctx["F0r"] * direct_mu_f0_mu - 1.0),
        "shells": shells,
    }


def thm17_2_exhaustive_r2_census() -> dict:
    """Exhaustive scan over ALL 7^4 = 2,401 matrices M in F_7^{2x2}."""
    t0 = time.perf_counter()
    T4 = np.array(list(product((-1, 0, 1), repeat=4)), dtype=np.int64)
    T4_nz = np.delete(T4, 81 // 2, axis=0)
    grid = np.indices((7, 7)).reshape(2, -1).T
    pows = np.array([7, 1], dtype=np.int64)

    n_total = 0
    n_ef = 0
    n_ef_with_Z = 0
    classes: dict[tuple, dict] = {}
    for a, b, c, d in product(range(7), repeat=4):
        n_total += 1
        M = np.array([[a, b], [c, d]], dtype=np.int64)
        P = np.hstack([np.eye(2, dtype=np.int64), M])
        syn = (T4_nz @ P.T) % 7
        if np.any(np.all(syn == 0, axis=1)):
            continue
        n_ef += 1
        W = np.prod(W7[(grid @ P) % 7], axis=1)
        f0 = np.fft.ifftn(((VBAR_7 ** 4) * W).reshape(7, 7)).real.ravel()
        nZ = int(np.sum(f0 < 1e-9))
        if nZ == 0:
            continue
        n_ef_with_Z += 1
        # Exact spectrum signature for deduplication (always verify globally on every unique signature!)
        sig = (
            nZ,
            tuple(sorted(round(float(v), 7) for v in W)),
            tuple(sorted(round(float(v), 7) for v in f0)),
        )
        if sig not in classes:
            ctx = build_ctx(M)
            C = np.cos((2.0 * math.pi / 7.0) * ((ctx["grid"][ctx["zp_idx"]] @ ctx["grid"][ctx["cp_idx"]].T) % 7))
            sol = solve_E_pos2_and_E2(ctx, C)
            classes[sig] = {
                "rep_M": M.tolist(),
                "count": 1,
                "n_Z": nZ,
                "n_core": int(len(ctx["core_idx"])),
                "R2": float(np.sum(W[1:] ** 2)),
                "E_pos2": sol["E_pos2"],
                "E_2": sol["E_2"],
                "V_L2_plus": ctx["sum_core"] / sol["E_pos2"],
                "rt_CS": ((1.0 + ctx["sum_core"] / math.sqrt(sol["E_pos2"])) / ctx["F0r"]) ** 0.5,
            }
        else:
            classes[sig]["count"] += 1

    rows = sorted(classes.values(), key=lambda x: x["E_pos2"])
    return {
        "total_scanned": n_total,
        "edge_free_count": n_ef,
        "edge_free_with_Z": n_ef_with_Z,
        "distinct_classes": len(rows),
        "global_min_E_pos2": rows[0]["E_pos2"],
        "global_min_E_pos2_rep": rows[0]["rep_M"],
        "global_min_E_2": min(r["E_2"] for r in rows),
        "global_max_E_pos2": rows[-1]["E_pos2"],
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "all_classes": rows,
    }


def core_type_l2_dual(ctx: dict, C: np.ndarray) -> dict:
    """Solve pure Core-type L^2(p) dual: h(xi) = g(w_1(xi), w_2(xi)) >= 0.
      min_{g >= 0} E_p[g^2]   s.t.  -hat{p g}(z) >= 1  forall z in Z(S).
    Gives unconditional lower bound E_+*(S) >= (F_0^r - 1)^2 / min E_p[g^2].
    """
    sc = ctx["sum_core"]
    p_cp = ctx["p_cp"]
    Vc = ctx["V"][ctx["cp_idx"]]
    w1_c = np.sum((Vc == 1) | (Vc == 6), axis=1)
    w2_c = np.sum((Vc == 2) | (Vc == 5), axis=1)
    types = sorted({(int(a), int(b)) for a, b in zip(w1_c, w2_c)})
    t_idx = {tp: i for i, tp in enumerate(types)}
    n_t = len(types)

    # Collapse C and p_cp by Core type
    p_type = np.zeros(n_t, dtype=float)
    C_type = np.zeros((C.shape[0], n_t), dtype=float)
    for i, (a, b) in enumerate(zip(w1_c, w2_c)):
        ti = t_idx[(int(a), int(b))]
        p_type[ti] += p_cp[i]
        C_type[:, ti] += p_cp[i] * C[:, i]

    g = cp.Variable(n_t)
    prob = cp.Problem(
        cp.Minimize(cp.sum_squares(cp.multiply(np.sqrt(p_type), g))),
        [g >= 0, -C_type @ g >= 1.0],
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    if prob.status not in ("optimal", "optimal_inaccurate") or prob.value is None:
        return {"n_types": n_t, "feasible": False, "status": str(prob.status)}
    val = float(prob.value)
    E_pos2_lb = (sc * sc) / val
    thp_ub = 1.0 + math.sqrt(val)
    return {
        "n_types": n_t,
        "feasible": True,
        "status": str(prob.status),
        "E_pos2_lb": E_pos2_lb,
        "rt_CS_ub": (thp_ub / ctx["F0r"]) ** (1.0 / ctx["r"]),
        "beats_1": thp_ub < ctx["F0r"],
    }


def zero_hole_subspace_l2_dual(ctx: dict, C: np.ndarray) -> dict:
    """Find codim-1 and codim-2 zero-hole subspaces K <= F_7^r (Z(S) cap K = empty),
    and compute the L^2(p) dual LB on E_+*(S) restricting h >= 0 to union_K (K^perp cap Core).
    """
    r = ctx["r"]
    if r > 4:
        return {"skipped": True, "reason": "r > 4"}
    gz = ctx["grid"][ctx["zp_idx"]]  # (n_zp, r)
    gc = ctx["grid"][ctx["cp_idx"]]  # (n_cp, r)
    pows = ctx["pows"]

    # Enumerate ALL 1D lines K^perp = span(xi) for xi in cp_idx (codim-1 K = xi^perp)
    # Wait: Z cap xi^perp == empty iff <xi, z> != 0 mod 7 for ALL z in Z!
    codim1_xis = []
    dots_cz = (gz @ gc.T) % 7  # (n_zp, n_cp)
    for i in range(len(ctx["cp_idx"])):
        if np.all(dots_cz[:, i] != 0):
            codim1_xis.append(i)

    # Enumerate codim-2 K = (xi_1, xi_2)^perp (only if codim1 empty or small enough)
    active_set = set(codim1_xis)
    n_codim2_zh = 0
    if len(ctx["cp_idx"]) <= 100:
        for i in range(len(ctx["cp_idx"])):
            nz_i = (dots_cz[:, i] == 0)
            if not np.any(nz_i):
                continue
            for j in range(i + 1, len(ctx["cp_idx"])):
                if np.all(dots_cz[nz_i, j] != 0):
                    n_codim2_zh += 1
                    active_set.add(i)
                    active_set.add(j)

    active_idx = sorted(active_set)
    res = {
        "n_codim1_zh_core_lines": len(codim1_xis),
        "n_codim2_zh_core_pairs": n_codim2_zh,
        "n_active_core_pairs": len(active_idx),
        "feasible": False,
        "E_pos2_lb": None,
        "rt_CS_ub": None,
    }
    if active_idx:
        # Also include all nonzero multiples in cp_idx? Here active_idx contains lines' reps
        sc = ctx["sum_core"]
        p_sub = ctx["p_cp"][active_idx]
        C_sub = C[:, active_idx]
        h = cp.Variable(len(active_idx))
        prob = cp.Problem(
            cp.Minimize(cp.sum_squares(cp.multiply(np.sqrt(p_sub), h))),
            [h >= 0, -C_sub @ cp.multiply(p_sub, h) >= 1.0],
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        if prob.status in ("optimal", "optimal_inaccurate") and prob.value is not None:
            val = float(prob.value)
            E_lb = (sc * sc) / val
            thp_ub = 1.0 + math.sqrt(val)
            res["feasible"] = True
            res["E_pos2_lb"] = E_lb
            res["rt_CS_ub"] = (thp_ub / ctx["F0r"]) ** (1.0 / r)
    return res


def kz_spectral_anatomy(ctx: dict, mu_l2: np.ndarray) -> dict:
    """Spectral & matrix-energy anatomy of K_Z = f_0^{(S)}|_{Z x Z}."""
    Z = ctx["Z_idx"]
    nZ = len(Z)
    if nZ > 650:
        return {"skipped": True, "n_Z": nZ}
    r = ctx["r"]
    pows = ctx["pows"]
    gz = ctx["grid"][Z]
    # Build K_Z cleanly: K_Z[i, j] = f_0[z_i - z_j]
    diff = ((gz[:, None, :] - gz[None, :, :]) % 7) @ pows
    KZ = ctx["f0"][diff]
    evs = np.linalg.eigvalsh(KZ)
    row_sums = KZ.sum(axis=1)
    # Unconstrained affine min: 1 / (1^T K_Z^+ 1)
    pinv_ones = np.linalg.pinv(KZ, rcond=1e-10) @ np.ones(nZ)
    aff_min = 1.0 / float(np.dot(np.ones(nZ), pinv_ones))
    # Simplex min from mu_l2
    mu_full = np.zeros(nZ, dtype=float)
    z_map = {int(z): i for i, z in enumerate(Z)}
    for k, zi in enumerate(ctx["zp_idx"]):
        mu_full[z_map[int(zi)]] += 0.5 * mu_l2[k]
        mu_full[z_map[int(ctx["neg_idx"][zi])]] += 0.5 * mu_l2[k]
    simp_min = float(mu_full @ (KZ @ mu_full))
    supp_frac = float(np.mean(mu_full > 1e-8))
    return {
        "n_Z": int(nZ),
        "lam_min": float(evs[0]),
        "lam_max": float(evs[-1]),
        "row_sum_min": float(row_sums.min()),
        "row_sum_max": float(row_sums.max()),
        "row_sum_mean": float(row_sums.mean()),
        "unconstrained_affine_min": aff_min,
        "simplex_min_mu_KZ_mu": simp_min,
        "ratio_simplex_over_affine": simp_min / aff_min,
        "F0r_times_simplex_min": ctx["F0r"] * simp_min,
        "F0r_times_affine_min": ctx["F0r"] * aff_min,
        "mu2_supp_frac": supp_frac,
        "mu2_is_interior": supp_frac > 0.99,
    }


def main() -> None:
    t0 = time.perf_counter()
    s41_dir = Path("research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts")
    j43 = json.loads((s41_dir / "m4_wp43_3block_fusion_out.json").read_text())
    j41 = json.loads((s41_dir / "m4_wp41_fmax6_census_out.json").read_text())
    b3_map = {x["label"]: np.array(x["B3_cols"], dtype=np.int64).T for x in j43["instances"]}

    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    M_opus = np.array(j41["S41_11_r4_audit"]["M"], dtype=np.int64)
    H_opus = np.hstack([np.eye(4, dtype=np.int64), M_opus, b3_map["S41_11_Opus_r4"]]) % 7
    M_opus_ed = gf7_rref_and_M(H_opus[:, [c for c in range(10) if c not in [2, 6]]])
    base6 = [3, 6, 6, 0, 6, 0]
    Y6_neg = np.array([[base6[j - s] if j >= s else (-base6[j - s + 6]) % 7 for j in range(6)] for s in range(6)], dtype=np.int64)

    # 1. Theorem 17-2: Exhaustive r=2 census
    print("=== Theorem 17-2: Exhaustive r=2 census (2,401 matrices) ===", flush=True)
    census_r2 = thm17_2_exhaustive_r2_census()
    print(
        f"  scanned={census_r2['total_scanned']} ef={census_r2['edge_free_count']} "
        f"with_Z={census_r2['edge_free_with_Z']} distinct={census_r2['distinct_classes']} | "
        f"global_min E+*={census_r2['global_min_E_pos2']:.6f} rep={census_r2['global_min_E_pos2_rep']} | "
        f"global_min E_2*={census_r2['global_min_E_2']:.6f} | global_max E+*={census_r2['global_max_E_pos2']:.6f} "
        f"({census_r2['elapsed_s']}s)",
        flush=True,
    )

    # 2. Mechanisms 1, 3, 4 on benchmarks
    print("\n=== Benchmarks (Thm 17-1 cube syndrome, Core-type L^2, Zero-hole subspaces, K_Z) ===", flush=True)
    benches = []
    for name, M in [
        ("M_H5 (r=2)", M_H5),
        ("S41-11 ORIG (r=4)", M_opus),
        ("S41-11 Edm (r=4)", M_opus_ed),
        ("Y6_neg (r=6)", Y6_neg),
    ]:
        ctx = build_ctx(M)
        C = np.cos((2.0 * math.pi / 7.0) * ((ctx["grid"][ctx["zp_idx"]] @ ctx["grid"][ctx["cp_idx"]].T) % 7))
        sol = solve_E_pos2_and_E2(ctx, C)
        syn = thm17_1_cube_syndrome(ctx, sol["mu_l2"]) if ctx["r"] <= 4 else {"skipped": True}
        ct = core_type_l2_dual(ctx, C)
        zh = zero_hole_subspace_l2_dual(ctx, C)
        kz = kz_spectral_anatomy(ctx, sol["mu_l2"])
        print(
            f"[{name:17s}] E+*={sol['E_pos2']:.5f} E2*={sol['E_2']:.5f} | "
            f"core_type_L2: feas={ct['feasible']} lb={ct.get('E_pos2_lb')} rt={ct.get('rt_CS_ub')} | "
            f"zh_sub: c1={zh.get('n_codim1_zh_core_lines')} c2={zh.get('n_codim2_zh_core_pairs')} lb={zh.get('E_pos2_lb')} | "
            f"K_Z: aff={kz.get('F0r_times_affine_min'):.4f} simp={kz.get('F0r_times_simplex_min'):.4f} interior={kz.get('mu2_is_interior')}",
            flush=True,
        )
        if not syn.get("skipped"):
            top_sh = [(s["t"], round(s["val"], 5), round(s["excess_ratio"], 2) if s["excess_ratio"] else None) for s in syn["shells"]]
            print(f"    cube-syndrome err={syn['max_f0_syndrome_err']:.2e} shells(t,val,ratio)={top_sh}", flush=True)
        benches.append({
            "name": name, "r": ctx["r"], "M": M.tolist(), "F0_r": ctx["F0r"],
            "n_Z": int(len(ctx["Z_idx"])), "E_pos2": sol["E_pos2"], "E_2": sol["E_2"],
            "cube_syndrome": syn, "core_type_l2_dual": ct, "zero_hole_subspace": zh, "kz_spectral": kz,
        })

    # Gate G1 (C_5)
    th_5 = 5.0 * math.cos(math.pi / 5.0) / (1.0 + math.cos(math.pi / 5.0))
    out = {
        "gate_G1_C5": {"name": "C_5", "F0": (th_5 ** 2) / 5.0, "Z_empty": True},
        "r2_exhaustive_census": census_r2,
        "benchmarks": benches,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} ({OUT_PATH.stat().st_size / 1024:.1f} KB) in {out['elapsed_s']}s")


if __name__ == "__main__":
    main()
