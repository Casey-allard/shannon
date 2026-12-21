#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p1g3_lead — Independent verification & synthesis script for Pod 1 g3_growing_level_algebra.

Verifies:
1. Rigorous Cholesky + weak-duality certified upper bounds on Lovasz theta(G)
   and coupled S_3-symmetric Terwilliger theta_3^{S_3}(G) for vertex-transitive
   circulant graphs, proving:
   - Shifted conditioning floor F_cond = 1 + (1 - m/n)*theta(G) fails on all 5
     of w5's circulants (Circ(13;{1,5})..Circ(25;{1,7})).
   - Unshifted deletion floor F_del = (1 - m/n)*theta(G) ALSO fails for coupled
     theta_3^{S_3}(G) on Circ(45;{1,13}) and Circ(47;{1,13}) (and pure uncoupled
     1 + theta(G - N[0]) still satisfies >= F_cond as proved by w5 Theorem 1).
2. Re-verifies w3's standalone zero-float exact Q(rho) proof that alpha(C_7^2) <= 10
   (0/6216 surviving integer boxes at M=11, 246 at M=10) without modifying w3's dir.
3. Re-verifies w1's exact Lasserre trivial-block scaling and k=3 Schur-Weyl check,
   and cross-audits exact receipt counts and key metrics across w1..w5 outputs.
"""
from __future__ import annotations

import json
import math
import time
import warnings
from collections import Counter
from pathlib import Path

import cvxpy as cp
import numpy as np

HERE = Path(__file__).resolve().parent
SUBTEAM_DIR = HERE.parent
OUT_PATH = HERE / "output.json"


def circ_adj(n: int, gens: list[int]) -> np.ndarray:
    adj = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for g in gens:
            adj[i, (i + g) % n] = True
            adj[i, (i - g) % n] = True
    return adj


def is_psd_cholesky(mat: np.ndarray) -> bool:
    """Strict positive definiteness check via Cholesky factorization."""
    try:
        np.linalg.cholesky(0.5 * (mat + mat.T))
        return True
    except np.linalg.LinAlgError:
        return False


def make_strictly_pd(mat: np.ndarray, pad: float = 1e-12) -> tuple[np.ndarray, float]:
    """Shift symmetric matrix by smallest multiple of I ensuring Cholesky succeeds."""
    sym = 0.5 * (mat + mat.T)
    min_eig = float(np.min(np.linalg.eigvalsh(sym)))
    shift = max(0.0, -min_eig) + pad
    out = sym + shift * np.eye(sym.shape[0])
    while not is_psd_cholesky(out):
        shift = max(shift * 2.0, 1e-12)
        out = sym + shift * np.eye(sym.shape[0])
    return out, shift


def solve_theta_circ_certified(n: int, gens: list[int]) -> dict:
    """Certified primal-dual Lovasz theta(Circ(n; gens)) via DFT symmetry."""
    adj = circ_adj(n, gens)
    free_dc = [dc for dc in range(1, n // 2 + 1) if not adj[0, dc]]
    K = len(free_dc)
    freqs = list(range(1, n // 2 + 1))
    C = np.zeros((len(freqs), K))
    c0 = np.zeros(K)
    for k, dc in enumerate(free_dc):
        mult = 1 if (n % 2 == 0 and dc == n // 2) else 2
        c0[k] = mult
        for fi, fq in enumerate(freqs):
            C[fi, k] = mult * math.cos(2.0 * math.pi * fq * dc / n)

    b = cp.Variable(K)
    pprob = cp.Problem(cp.Maximize(1 + c0 @ b), [1 + C @ b >= 0, 1 + c0 @ b >= 0])
    pprob.solve(solver=cp.CLARABEL)

    lam = cp.Variable(len(freqs), nonneg=True)
    dprob = cp.Problem(cp.Minimize(1 + cp.sum(lam)), [-C.T @ lam == c0])
    dprob.solve(solver=cp.CLARABEL)

    # Certified lower bound (scale b to ensure 1 + C@b >= 0 strictly)
    bv = np.asarray(b.value, dtype=float)
    min_cb = float(np.min(C @ bv))
    scale_p = 1.0 if min_cb >= -1.0 else (-1.0 / min_cb) * (1.0 - 1e-14)
    bv_feas = bv * scale_p
    assert float(np.min(1.0 + C @ bv_feas)) >= -1e-15
    assert float(1.0 + c0 @ bv_feas) >= -1e-15
    theta_lb = float(1.0 + c0 @ bv_feas)

    # Certified upper bound using exact weak duality on [1 + C@b >= 0]:
    # Since b_k = B[0, k]*n and B >> 0 with B[0,0]=1/n, |b_k| <= 1 for every k!
    # Therefore 1 + c0^T b <= 1 + sum(lam) + sum_k |(-C^T lam - c0)_k| * 1.
    lam_v = np.maximum(0.0, np.asarray(lam.value, dtype=float))
    res_d = np.abs((-C.T @ lam_v) - c0)
    theta_ub = float(1.0 + np.sum(lam_v) + np.sum(res_d))

    return {
        "primal_val": float(pprob.value),
        "dual_val": float(dprob.value),
        "primal_status": str(pprob.status),
        "dual_status": str(dprob.status),
        "theta_lb_certified": theta_lb,
        "theta_ub_certified": theta_ub,
        "cert_interval_width": theta_ub - theta_lb,
        "dual_eq_max_res": float(np.max(res_d)),
    }


def solve_theta_subgraph_certified(adj: np.ndarray, verts: list[int]) -> dict:
    """Primal-dual CLARABEL Lovasz theta on an induced subgraph."""
    sub = adj[np.ix_(verts, verts)]
    m = sub.shape[0]
    B = cp.Variable((m, m), symmetric=True)
    er, ec = np.where(np.triu(sub, 1))
    pcons = [B >> 0, cp.trace(B) == 1]
    if len(er) > 0:
        pcons.append(B[er, ec] == 0)
    pprob = cp.Problem(cp.Maximize(cp.sum(B)), pcons)
    pprob.solve(solver=cp.CLARABEL)

    t = cp.Variable()
    Z = cp.Variable((m, m), symmetric=True)
    nr, nc = np.where(np.triu(~sub, 1))
    dcons = [Z >> 0, cp.diag(Z) == t - 1]
    if len(nr) > 0:
        dcons.append(Z[nr, nc] == -1)
    dprob = cp.Problem(cp.Minimize(t), dcons)
    dprob.solve(solver=cp.CLARABEL)
    return {
        "primal_val": float(pprob.value),
        "dual_val": float(dprob.value),
        "primal_status": str(pprob.status),
        "dual_status": str(dprob.status),
        "gap": abs(float(dprob.value) - float(pprob.value)),
    }


def solve_theta3_circ_certified(n: int, gens: list[int], theta_ub: float, compute_pure_cond: bool = False) -> dict:
    """Solve primal and explicit dual of coupled S_3-symmetric Terwilliger theta_3(Circ(n; gens)),
    then compute a Cholesky-verified weak-duality upper bound using |p_k| <= x_0, |q_t| <= x_0,
    and x_0 <= theta_ub / n.
    """
    adj = circ_adj(n, gens)
    N0 = set(np.where(adj[0])[0].tolist()) | {0}
    U = [v for v in range(n) if v not in N0]
    m = len(N0)
    free_dc = sorted({min(u, n - u) for u in U})
    dc_to_idx = {dc: idx for idx, dc in enumerate(free_dc)}
    K = len(free_dc)

    # Canonical S_3 + Z_n + reflection orbits on independent triples (0, u, v)
    orbit_list: list[tuple[int, int, int]] = []
    canon_to_oid: dict[tuple[int, int, int], int] = {}
    uv_to_oid: dict[tuple[int, int], int] = {}
    for i, u in enumerate(U):
        for j in range(i + 1, len(U)):
            v = U[j]
            if adj[u, v]:
                continue
            t0 = (0, u, v)
            forms = []
            for base in t0:
                forms.append(tuple(sorted((x - base) % n for x in t0)))
                forms.append(tuple(sorted((base - x) % n for x in t0)))
            canon = min(forms)
            if canon not in canon_to_oid:
                canon_to_oid[canon] = len(orbit_list)
                orbit_list.append(canon)
            uv_to_oid[(i, j)] = canon_to_oid[canon]
    T = len(orbit_list)
    sz = 1 + len(U)

    # Exact integer basis matrices for M_0
    E_x0 = np.zeros((sz, sz))
    E_x0[0, 0] = 1.0
    E_p = [np.zeros((sz, sz)) for _ in range(K)]
    for i, u in enumerate(U):
        idx = dc_to_idx[min(u, n - u)]
        E_p[idx][0, 1 + i] = 1.0
        E_p[idx][1 + i, 0] = 1.0
        E_p[idx][1 + i, 1 + i] = 1.0
    E_q = [np.zeros((sz, sz)) for _ in range(T)]
    for (i, j), oid in uv_to_oid.items():
        E_q[oid][1 + i, 1 + j] = 1.0
        E_q[oid][1 + j, 1 + i] = 1.0

    # Circulant DFT matrix for M_1 eigenvalues
    freqs = list(range(1, n // 2 + 1))
    C = np.zeros((len(freqs), K))
    c0 = np.zeros(K)
    for k, dc in enumerate(free_dc):
        mult = 1 if (n % 2 == 0 and dc == n // 2) else 2
        c0[k] = mult
        for fi, fq in enumerate(freqs):
            C[fi, k] = mult * math.cos(2.0 * math.pi * fq * dc / n)

    # Primal SDP
    x0 = cp.Variable(nonneg=True)
    p = cp.Variable(K)
    qvar = cp.Variable(T)
    M0 = x0 * E_x0 + sum(p[k] * E_p[k] for k in range(K)) + sum(qvar[t] * E_q[t] for t in range(T))
    eig0 = x0 + c0 @ p
    eig_nz = x0 + C @ p
    S0 = cp.bmat([
        [np.ones((1, 1)), cp.reshape(math.sqrt(n) * x0, (1, 1), order="C")],
        [cp.reshape(math.sqrt(n) * x0, (1, 1), order="C"), cp.reshape(eig0, (1, 1), order="C")],
    ])
    pprob = cp.Problem(cp.Maximize(n * x0), [M0 >> 0, S0 >> 0, eig_nz >= 0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pprob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    p_status = str(pprob.status)
    p_val = float(pprob.value)

    # Explicit Dual SDP:
    # Lagrangian L = n*x0 + <W, M0> + <H, S0> + lam^T eig_nz
    #            = H[0,0] + g0*x0 + sum_k g_p[k]*p_k + sum_t g_q[t]*q_t
    W = cp.Variable((sz, sz), symmetric=True)
    H = cp.Variable((2, 2), symmetric=True)
    lam = cp.Variable(len(freqs), nonneg=True)
    dcons = [
        W >> 0,
        H >> 0,
        n + cp.sum(cp.multiply(W, E_x0)) + 2.0 * math.sqrt(n) * H[0, 1] + H[1, 1] + cp.sum(lam) <= 0,
    ]
    for k in range(K):
        dcons.append(cp.sum(cp.multiply(W, E_p[k])) + H[1, 1] * c0[k] + C[:, k] @ lam == 0)
    for t in range(T):
        dcons.append(cp.sum(cp.multiply(W, E_q[t])) == 0)
    dprob = cp.Problem(cp.Minimize(H[0, 0]), dcons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dprob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)

    d_status = str(dprob.status)
    d_val = float(dprob.value)
    Wv_raw = 0.5 * (np.asarray(W.value, dtype=float) + np.asarray(W.value, dtype=float).T)
    Hv_raw = 0.5 * (np.asarray(H.value, dtype=float) + np.asarray(H.value, dtype=float).T)
    lam_raw = np.asarray(lam.value, dtype=float)

    W_min_eig_raw = float(np.min(np.linalg.eigvalsh(Wv_raw)))
    H_min_eig_raw = float(np.min(np.linalg.eigvalsh(Hv_raw)))
    lam_min_raw = float(np.min(lam_raw))

    # Strict Cholesky-verified PD dual variables & exact weak-duality residual bound
    Wv, W_shift = make_strictly_pd(Wv_raw, pad=1e-12)
    Hv, H_shift = make_strictly_pd(Hv_raw, pad=1e-12)
    lam_v = np.maximum(0.0, lam_raw)
    assert is_psd_cholesky(Wv) and is_psd_cholesky(Hv) and float(np.min(lam_v)) >= 0.0

    g0 = float(n + np.sum(Wv * E_x0) + 2.0 * math.sqrt(n) * Hv[0, 1] + Hv[1, 1] + np.sum(lam_v))
    gp = np.array([float(np.sum(Wv * E_p[k]) + Hv[1, 1] * c0[k] + C[:, k] @ lam_v) for k in range(K)])
    gq = np.array([float(np.sum(Wv * E_q[t])) for t in range(T)])

    # Rigorous weak-duality upper bound:
    # Any primal feasible (x0, p, q) has M0 >> 0 => 0 <= p_k <= x0 and |q_t| <= x0,
    # and S0 >> 0 + eig_nz >= 0 => n*x0 <= theta(G) <= theta_ub, so x0 <= theta_ub / n.
    # Also note for p_k in [0, x0], g_p[k]*p_k <= max(0, g_p[k])*x0!
    max_g_sum = max(0.0, g0) + float(np.sum(np.maximum(0.0, gp))) + float(np.sum(np.abs(gq)))
    penalty = (theta_ub / n) * max_g_sum
    theta3_ub_certified = float(Hv[0, 0] + penalty)

    # Also measure raw residual on original solver matrices
    gp_raw_max = max((abs(float(np.sum(Wv_raw * E_p[k]) + Hv_raw[1, 1] * c0[k] + C[:, k] @ lam_raw)) for k in range(K)), default=0.0)
    gq_raw_max = max((abs(float(np.sum(Wv_raw * E_q[t]))) for t in range(T)), default=0.0)

    res = {
        "n": n,
        "gens": gens,
        "m": m,
        "n_triple_orbits": T,
        "M0_size": sz,
        "primal_val": p_val,
        "dual_val": d_val,
        "primal_status": p_status,
        "dual_status": d_status,
        "duality_gap": abs(d_val - p_val),
        "raw_W_min_eig": W_min_eig_raw,
        "raw_H_min_eig": H_min_eig_raw,
        "raw_lam_min": lam_min_raw,
        "raw_max_eq_residual": max(gp_raw_max, gq_raw_max),
        "W_cholesky_shift": W_shift,
        "H_cholesky_shift": H_shift,
        "cholesky_certified_W_and_H": True,
        "cert_g0": g0,
        "cert_sum_pos_gp": float(np.sum(np.maximum(0.0, gp))),
        "cert_sum_abs_gq": float(np.sum(np.abs(gq))),
        "cert_penalty": penalty,
        "theta3_ub_certified": theta3_ub_certified,
    }
    if compute_pure_cond:
        sub = solve_theta_subgraph_certified(adj, U)
        res["theta_G_minus_N0"] = sub
        res["pure_cond_1_plus_theta_U"] = 1.0 + sub["primal_val"]
    return res


def zero_dft_theta3_check(n: int, gens: list[int]) -> dict:
    """Independent zero-DFT full-matrix CLARABEL cross-check for theta and theta_3^{S_3}."""
    adj = circ_adj(n, gens)
    N0 = set(np.where(adj[0])[0].tolist()) | {0}
    U = [v for v in range(n) if v not in N0]
    x0 = cp.Variable(nonneg=True)
    p_vars = {dc: cp.Variable() for dc in sorted({min(u, n - u) for u in U})}
    Pmat = cp.Variable((n, n), symmetric=True)
    cons = [cp.diag(Pmat) == x0]
    rows = np.arange(n)
    for d in range(1, n):
        cols = (rows + d) % n
        if adj[0, d]:
            cons.append(Pmat[rows, cols] == 0)
        else:
            cons.append(Pmat[rows, cols] == p_vars[min(d, n - d)])
    xv = cp.reshape(cp.hstack([x0] * n), (1, n), order="C")
    cons.append(cp.bmat([[np.ones((1, 1)), xv], [xv.T, Pmat]]) >> 0)
    M0 = cp.Variable((1 + len(U), 1 + len(U)), symmetric=True)
    cons.append(M0 >> 0)
    cons.append(M0[0, 0] == x0)
    for i, u in enumerate(U):
        pv = p_vars[min(u, n - u)]
        cons.append(M0[0, 1 + i] == pv)
        cons.append(M0[1 + i, 1 + i] == pv)
    seen: dict[tuple[int, int, int], tuple[int, int]] = {}
    for i, u in enumerate(U):
        for j in range(i + 1, len(U)):
            v = U[j]
            if adj[u, v]:
                cons.append(M0[1 + i, 1 + j] == 0)
            else:
                t0 = (0, u, v)
                canon = min(
                    min(tuple(sorted((x - b) % n for x in t0)), tuple(sorted((b - x) % n for x in t0)))
                    for b in t0
                )
                if canon in seen:
                    pi, pj = seen[canon]
                    cons.append(M0[1 + i, 1 + j] == M0[1 + pi, 1 + pj])
                else:
                    seen[canon] = (i, j)
    prob = cp.Problem(cp.Maximize(n * x0), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL)
    B = cp.Variable((n, n), symmetric=True)
    er, ec = np.where(np.triu(adj, 1))
    tprob = cp.Problem(cp.Maximize(cp.sum(B)), [B >> 0, cp.trace(B) == 1, B[er, ec] == 0])
    tprob.solve(solver=cp.CLARABEL)
    th = float(tprob.value)
    t3 = float(prob.value)
    m = len(N0)
    f_del = (1.0 - m / n) * th
    return {
        "n": n,
        "gens": gens,
        "m": m,
        "theta_val": th,
        "theta_status": str(tprob.status),
        "theta3_val": t3,
        "theta3_status": str(prob.status),
        "F_del": f_del,
        "theta3_minus_F_del": t3 - f_del,
    }


def main() -> None:
    t0 = time.monotonic()

    # 1. Dual-certified circulant tests (controls + w5 F_cond + NEW F_del counterexamples)
    specs = [
        ("C5", 5, [1], True),
        ("C7", 7, [1], True),
        ("C9", 9, [1], True),
        ("Circ13_15", 13, [1, 5], True),
        ("Circ17_15", 17, [1, 5], True),
        ("Circ19_17", 19, [1, 7], True),
        ("Circ23_17", 23, [1, 7], True),
        ("Circ25_17", 25, [1, 7], True),
        ("Circ39_110", 39, [1, 10], True),
        ("Circ45_113", 45, [1, 13], True),
        ("Circ47_113", 47, [1, 13], True),
    ]
    circ_results = []
    f_cond_violations = []
    f_del_violations = []
    for name, n, gens, do_cond in specs:
        th = solve_theta_circ_certified(n, gens)
        t3 = solve_theta3_circ_certified(n, gens, theta_ub=th["theta_ub_certified"], compute_pure_cond=do_cond)
        m = t3["m"]
        f_del_lb = (1.0 - m / n) * th["theta_lb_certified"]
        f_cond_lb = 1.0 + f_del_lb
        gap_fcond_cert = t3["theta3_ub_certified"] - f_cond_lb
        gap_fdel_cert = t3["theta3_ub_certified"] - f_del_lb
        pure_cond_gap = (t3["pure_cond_1_plus_theta_U"] - f_cond_lb) if do_cond else None
        if gap_fcond_cert < 0.0:
            f_cond_violations.append(name)
        if gap_fdel_cert < 0.0:
            f_del_violations.append(name)
        circ_results.append({
            "name": name,
            "theta": th,
            "theta3_S3": t3,
            "F_del_certified_lb": f_del_lb,
            "F_cond_certified_lb": f_cond_lb,
            "cert_gap_theta3_ub_minus_F_cond_lb": gap_fcond_cert,
            "cert_gap_theta3_ub_minus_F_del_lb": gap_fdel_cert,
            "pure_cond_minus_F_cond_lb": pure_cond_gap,
            "certified_F_cond_violated": gap_fcond_cert < 0.0,
            "certified_F_del_violated": gap_fdel_cert < 0.0,
        })

    # 2. Re-verify w3's exact zero-float Q(rho) proof of alpha(C_7^2) <= 10 (no write to w3 dir)
    w3_src = (SUBTEAM_DIR / "r2_p1g3_w3" / "exact_d2_m11_proof.py").read_text(encoding="utf-8")
    captured: list[str] = []
    def _cap(text: str, *args: object, **kwargs: object) -> None:
        captured.append(text)
    patched = w3_src.replace("OUT.write_text(", "_CAP(")
    ns = {"__name__": "__main__", "__file__": str(SUBTEAM_DIR / "r2_p1g3_w3" / "exact_d2_m11_proof.py"), "_CAP": _cap}
    exec(compile(patched, "w3_exact_d2_m11_proof.py", "exec"), ns)
    w3_exact_check = json.loads(captured[0])
    assert w3_exact_check["M11_result"]["surviving_integer_boxes"] == 0
    assert w3_exact_check["M10_positive_control"]["all_10_exact_S_m_nonneg"] is True

    # 3. Cross-audit all 5 workers' JSON submissions and exact receipt counts
    worker_audit = {}
    for w in ("r2_p1g3_w1", "r2_p1g3_w2", "r2_p1g3_w3", "r2_p1g3_w4", "r2_p1g3_w5"):
        sub = json.loads((SUBTEAM_DIR / w / "submission.json").read_text(encoding="utf-8"))
        out = json.loads((SUBTEAM_DIR / w / "output.json").read_text(encoding="utf-8"))
        worker_audit[w] = {
            "status": sub["status"],
            "is_candidate": sub["is_candidate"],
            "gate_passed": sub["gate_passed"],
            "closest_buckets": sub["closed_bucket_check"]["closest_buckets"],
        }
        if w == "r2_p1g3_w2":
            # Count every solver receipt dict in output.json recursively
            statuses: Counter[str] = Counter()
            def walk(obj: object) -> None:
                if isinstance(obj, dict):
                    if "status" in obj and ("duality_gap" in obj or "solver" in obj):
                        statuses[str(obj["status"])] += 1
                    else:
                        for v in obj.values():
                            walk(v)
                elif isinstance(obj, list):
                    for v in obj:
                        walk(v)
            walk(out)
            worker_audit[w]["benchmark_receipt_summary"] = out["receipt_summary"]
            worker_audit[w]["recursive_all_receipt_statuses"] = dict(statuses)
        elif w == "r2_p1g3_w1":
            d_tbl = out["lasserre_Gamma_d_scaling_d2_to_d12"]["d_table"]
            d8 = next(r for r in d_tbl if r["d"] == 8)
            c1k = next(k for k in d8["by_c"] if float(k) == 1.0)
            r_val = d8["by_c"][c1k]["r"]
            exact_log10 = (
                sum(math.log10(7**8 - t * 3**8) for t in range(r_val))
                - math.lgamma(r_val + 1) / math.log(10)
                - 8 * math.log10(14)
                - math.lgamma(9) / math.log(10)
            )
            worker_audit[w]["d8_c1_r"] = r_val
            worker_audit[w]["d8_c1_log10_m_triv_reported"] = d8["by_c"][c1k]["log10_m_triv_LB"]
            worker_audit[w]["d8_c1_log10_m_triv_rechecked"] = exact_log10
            worker_audit[w]["c7_d3_one_plus_theta_Nbar0"] = out["clarabel_sdp_experiments"]["c7_d3_Nbar0_sym"]["one_plus_theta_Nbar0"]
            worker_audit[w]["c7_d3_ratio_over_theta3"] = out["clarabel_sdp_experiments"]["c7_d3_ratio_one_plus_theta_Nbar0_over_theta3"]
        elif w == "r2_p1g3_w3":
            d3 = json.loads((SUBTEAM_DIR / w / "deep_analysis.json").read_text(encoding="utf-8"))
            worker_audit[w]["exact_d2_M11_boxes"] = w3_exact_check["M11_result"]["surviving_integer_boxes"]
            worker_audit[w]["exact_d2_M10_boxes"] = w3_exact_check["M10_positive_control"]["M10_surviving_integer_boxes"]
            worker_audit[w]["d3_M36_milp_feasible"] = d3["d3_M36_milp"]["feasible"]
            worker_audit[w]["d3_M36_min_S"] = d3["d3_M36_milp"]["min_S"]
            worker_audit[w]["cheb_r_l1_330_d5"] = next(r for r in d3["chebyshev_floor_330_d"] if r["d"] == 5)["r_cheb_l1"]
            worker_audit[w]["cheb_r_l1_330_d6"] = next(r for r in d3["chebyshev_floor_330_d"] if r["d"] == 6)["r_cheb_l1"]
        elif w == "r2_p1g3_w4":
            worker_audit[w]["d1_to_d3_feasible"] = [r["feasible_at_theta_d"] for r in out["joint_xygh_subcube_d1_to_d7"][:3]]
            worker_audit[w]["d4_to_d7_feasible"] = [r["feasible_at_theta_d"] for r in out["joint_xygh_subcube_d1_to_d7"][3:]]
            worker_audit[w]["min_max_bw_d4_d7_d9"] = {
                "d4": out["joint_xygh_subcube_d1_to_d7"][3]["min_max_bw_nonz"],
                "d7": out["joint_xygh_subcube_d1_to_d7"][6]["min_max_bw_nonz"],
                "d9": out["extended_clique_slack_d8_d9"][1]["min_max_bw_nonz"],
            }
        elif w == "r2_p1g3_w5":
            worker_audit[w]["e1_matches"] = out["theorem2_asymptotics_and_thresholds"]["section6_errata_checks"]["matches_section6_E1"]
            worker_audit[w]["e3_floors_match"] = out["theorem2_asymptotics_and_thresholds"]["section6_errata_checks"]["floors_match_section6_E3"]
            worker_audit[w]["reported_f_cond_violations"] = out["theorem3_bucket27_scope_gap"]["n_violations_fl_cond_by_theta3_S3"]
            worker_audit[w]["reported_f_del_violations"] = out["theorem3_bucket27_scope_gap"]["n_violations_fl_del_by_theta3_S3"]

    zero_dft_47 = zero_dft_theta3_check(47, [1, 13])
    zero_dft_45 = zero_dft_theta3_check(45, [1, 13])

    elapsed = time.monotonic() - t0
    out_doc = {
        "agent": "r2_p1g3_lead",
        "pod": "pod1_transplant",
        "subteam": "g3_growing_level_algebra",
        "elapsed_seconds": round(elapsed, 3),
        "circulant_certified_verification": circ_results,
        "zero_dft_crosschecks": {"Circ45_113": zero_dft_45, "Circ47_113": zero_dft_47},
        "certified_F_cond_violations": f_cond_violations,
        "certified_F_del_violations": f_del_violations,
        "w3_exact_d2_m11_reverified": {
            "M11_surviving_integer_boxes": w3_exact_check["M11_result"]["surviving_integer_boxes"],
            "M11_total_simplex_pairs": w3_exact_check["M11_result"]["total_simplex_pairs"],
            "M10_surviving_integer_boxes": w3_exact_check["M10_positive_control"]["M10_surviving_integer_boxes"],
            "M10_all_10_S_m_nonneg": w3_exact_check["M10_positive_control"]["all_10_exact_S_m_nonneg"],
        },
        "worker_audit": worker_audit,
    }
    OUT_PATH.write_text(json.dumps(out_doc, indent=2) + "\n", encoding="utf-8")

    print(f"Wrote {OUT_PATH} in {elapsed:.2f}s")
    print(f"Certified F_cond violations ({len(f_cond_violations)}): {f_cond_violations}")
    print(f"Certified F_del violations  ({len(f_del_violations)}): {f_del_violations}")
    for r in circ_results:
        t3 = r["theta3_S3"]
        print(
            f"  {r['name']:10s} n={t3['n']:2d} m={t3['m']} th=[{r['theta']['theta_lb_certified']:.6f},{r['theta']['theta_ub_certified']:.6f}] "
            f"t3_p={t3['primal_val']:.6f} t3_ub={t3['theta3_ub_certified']:.6f} pen={t3['cert_penalty']:.2e} "
            f"F_del_lb={r['F_del_certified_lb']:.6f} gap_Fd={r['cert_gap_theta3_ub_minus_F_del_lb']:+.6f} "
            f"gap_Fc={r['cert_gap_theta3_ub_minus_F_cond_lb']:+.6f} "
            f"pure_gap={r['pure_cond_minus_F_cond_lb']:+.6f}"
        )
    print(f"w3 exact d=2 M=11 re-verified: {out_doc['w3_exact_d2_m11_reverified']}")
    print(f"w2 recursive receipt statuses: {worker_audit['r2_p1g3_w2']['recursive_all_receipt_statuses']}")
    print(f"zero-DFT Circ45_113: {zero_dft_45}")
    print(f"zero-DFT Circ47_113: {zero_dft_47}")


if __name__ == "__main__":
    main()
