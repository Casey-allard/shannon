#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Chunk 3 (Team Gamma-Verifier).

Writes ONLY inside chunk3/gamma_verifier/. Never imports from any team script.
"""
from __future__ import annotations

import ast
import hashlib
import itertools
import json
import math
import os
import pathlib
import re
import subprocess
import sys
import time
from typing import Any

import cvxpy as cp
import numpy as np

CAMPAIGN_DIR = pathlib.Path(
    "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
    "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy"
)
REPO_ROOT = CAMPAIGN_DIR.parents[2]
CHUNK3_DIR = CAMPAIGN_DIR / "chunk3"
OUT_DIR = CHUNK3_DIR / "gamma_verifier"
REPORT_PATH = OUT_DIR / "gamma_chunk3_report.json"

PYTHON_BIN = "/opt/homebrew/opt/python@3.15/bin/python3"
TEAMS = [
    "alpha_dnn_admm",
    "alpha_a1_2d3d",
    "beta_cp_subcones",
    "beta_f1c_generator",
]
SEEDS_DIR = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
)


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_json_finite(obj: Any, prefix: str = "$") -> list[str]:
    bad: list[str] = []
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            bad.append(f"{prefix}={obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            bad.extend(check_json_finite(v, f"{prefix}.{k}"))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            bad.extend(check_json_finite(v, f"{prefix}[{i}]"))
    return bad


def check_inventory_and_ast() -> dict[str, Any]:
    py_files: list[pathlib.Path] = []
    json_files: list[pathlib.Path] = []
    npz_files: list[pathlib.Path] = []
    for team in TEAMS:
        tdir = CHUNK3_DIR / team
        py_files.extend(sorted(tdir.rglob("*.py")))
        json_files.extend(sorted(tdir.rglob("*.json")))
        npz_files.extend(sorted(tdir.rglob("*.npz")))

    pycache_dirs = sorted(
        str(p.relative_to(CAMPAIGN_DIR))
        for p in CAMPAIGN_DIR.rglob("__pycache__")
        if p.is_dir()
    )

    py_checks: list[dict[str, Any]] = []
    forbidden_write_re = re.compile(
        r"(/tmp/|/mnt/|ShannonC7|papers/|RESULTS\.md|chunk1/|chunk2/)"
    )
    for pf in py_files:
        rel = str(pf.relative_to(CHUNK3_DIR))
        src = pf.read_text(encoding="utf-8")
        entry: dict[str, Any] = {
            "file": rel,
            "bytes": len(src.encode("utf-8")),
            "ast_ok": False,
            "compile_ok": False,
            "silent_excepts": [],
            "cuda_refs": [],
            "suspicious_path_refs": [],
        }
        try:
            tree = ast.parse(src, filename=str(pf))
            entry["ast_ok"] = True
            compile(src, str(pf), "exec")
            entry["compile_ok"] = True

            for node in ast.walk(tree):
                if isinstance(node, ast.ExceptHandler):
                    body_is_pass = (
                        len(node.body) == 1
                        and isinstance(node.body[0], (ast.Pass, ast.Continue))
                    )
                    is_bare = node.type is None
                    if is_bare or body_is_pass:
                        exc_name = (
                            "BARE"
                            if is_bare
                            else ast.unparse(node.type)
                        )
                        entry["silent_excepts"].append(
                            {
                                "line": node.lineno,
                                "type": exc_name,
                                "body": "pass/continue" if body_is_pass else "other",
                            }
                        )
        except Exception as exc:
            entry["error"] = repr(exc)

        for lineno, line in enumerate(src.splitlines(), 1):
            low = line.lower()
            if "cuda" in low and 'cuda_visible_devices=""' not in low.replace(" ", ""):
                # Allow empty string env checks or comments mentioning disabling cuda
                if "cuda_visible_devices" not in low:
                    entry["cuda_refs"].append({"line": lineno, "text": line.strip()[:120]})
            if forbidden_write_re.search(line):
                entry["suspicious_path_refs"].append(
                    {"line": lineno, "text": line.strip()[:120]}
                )
        py_checks.append(entry)

    json_checks: list[dict[str, Any]] = []
    for jf in json_files:
        rel = str(jf.relative_to(CHUNK3_DIR))
        try:
            data = json.loads(jf.read_text(encoding="utf-8"))
            bad = check_json_finite(data)
            json_checks.append(
                {"file": rel, "ok": len(bad) == 0, "nan_inf": bad[:10], "n_bad": len(bad)}
            )
        except Exception as exc:
            json_checks.append({"file": rel, "ok": False, "error": repr(exc)})

    npz_checks: list[dict[str, Any]] = []
    for nf in npz_files:
        rel = str(nf.relative_to(CHUNK3_DIR))
        try:
            with np.load(nf, allow_pickle=False) as z:
                keys_info = {}
                n_bad = 0
                for k in z.files:
                    arr = z[k]
                    is_num = np.issubdtype(arr.dtype, np.number)
                    bad_cnt = int(np.sum(~np.isfinite(arr))) if is_num else 0
                    n_bad += bad_cnt
                    keys_info[k] = {
                        "shape": list(arr.shape),
                        "dtype": str(arr.dtype),
                        "non_finite": bad_cnt,
                    }
                npz_checks.append(
                    {"file": rel, "ok": n_bad == 0, "allow_pickle": False, "keys": keys_info}
                )
        except Exception as exc:
            npz_checks.append({"file": rel, "ok": False, "error": repr(exc)})

    all_py_ok = all(e["ast_ok"] and e["compile_ok"] for e in py_checks)
    all_json_ok = all(e["ok"] for e in json_checks)
    all_npz_ok = all(e["ok"] for e in npz_checks)
    status = "PASS" if (all_py_ok and all_json_ok and all_npz_ok and len(pycache_dirs) == 0) else "FAIL"
    return {
        "status": status,
        "n_py": len(py_checks),
        "n_json": len(json_checks),
        "n_npz": len(npz_checks),
        "pycache_dirs": pycache_dirs,
        "py_checks": py_checks,
        "json_checks": json_checks,
        "npz_checks": npz_checks,
    }


def make_cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[(i + 1) % n, i] = 1
    return A


def solve_lovasz_theta_sdp(A: np.ndarray, c: np.ndarray | None = None) -> tuple[float, np.ndarray]:
    """Independent CLARABEL primal SDP: max c^T diag(X)? No, max <sqrt(c)sqrt(c)^T, X>."""
    n = A.shape[0]
    if c is None:
        w = np.ones(n)
    else:
        w = np.sqrt(np.asarray(c, dtype=float))
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0)
    obj = cp.Maximize(w @ X @ w)
    prob = cp.Problem(obj, cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status {prob.status}"
    Xv = 0.5 * (X.value + X.value.T)
    return float(prob.value), Xv


def verify_beta_cp_subcones() -> dict[str, Any]:
    res_path = CHUNK3_DIR / "beta_cp_subcones/results.json"
    rep_text = (CHUNK3_DIR / "beta_cp_subcones/REPORT.md").read_text(encoding="utf-8")
    data = json.loads(res_path.read_text(encoding="utf-8"))

    # 1. Exact algebraic X_lov(C_7) identity using s = 2 cos(pi/7)
    s = 2.0 * math.cos(math.pi / 7.0)
    cubic_res = s**3 - s**2 - 2.0 * s + 1.0
    theta_c7_exact = 7.0 * s / (s + 2.0)

    A_c7 = make_cycle_adj(7)
    A2 = np.zeros((7, 7), dtype=float)
    A3 = np.zeros((7, 7), dtype=float)
    for i in range(7):
        for j in range(7):
            d = min((i - j) % 7, (j - i) % 7)
            if d == 2:
                A2[i, j] = 1.0
            elif d == 3:
                A3[i, j] = 1.0
    X_lov_c7 = (np.eye(7) + (s - 1.0) * A2 + (1.0 / (s + 1.0)) * A3) / 7.0
    tr_err = abs(float(np.trace(X_lov_c7)) - 1.0)
    edge_max = float(np.max(np.abs(X_lov_c7[A_c7 == 1])))
    J_ip = float(np.sum(X_lov_c7))
    theta_err = abs(J_ip - theta_c7_exact)
    eigs_c7 = np.linalg.eigvalsh(X_lov_c7)
    rank_c7 = int(np.sum(eigs_c7 > 1e-10))
    min_eig_c7 = float(eigs_c7[0])
    min_entry_c7 = float(np.min(X_lov_c7))

    lam2_formula = (1.0 - s * (s - 1.0) ** 2 + (s**2 - 2.0) / (s + 1.0) ** 2) / 49.0
    X_sq = X_lov_c7 ** 2
    # k=2 DFT eigenvector of C_7
    v2 = np.array([math.cos(2.0 * math.pi * 2 * j / 7.0) for j in range(7)])
    lam2_rayleigh = float((v2 @ X_sq @ v2) / (v2 @ v2))
    eigs_c7_sq = np.linalg.eigvalsh(X_sq)

    # 2. X_lov^{o 1.5} on C_5, Cbar_7, C_7
    th_c5, X_lov_c5 = solve_lovasz_theta_sdp(make_cycle_adj(5))
    th_cb7, X_lov_cb7 = solve_lovasz_theta_sdp(1 - np.eye(7, dtype=int) - A_c7)
    X_lov_c5_pos = np.maximum(X_lov_c5, 0.0)
    X_lov_cb7_pos = np.maximum(X_lov_cb7, 0.0)
    X_lov_c7_pos = np.maximum(X_lov_c7, 0.0)
    eig15_c5 = float(np.min(np.linalg.eigvalsh(X_lov_c5_pos ** 1.5)))
    eig15_cb7 = float(np.min(np.linalg.eigvalsh(X_lov_cb7_pos ** 1.5)))
    eig15_c7 = float(np.min(np.linalg.eigvalsh(X_lov_c7_pos ** 1.5)))

    # 3. Fresh exact analytic S^(2) unit-diagonal 3x3 non-convexity counterexample:
    # M1 = J_3 (M1^{o2} = J_3 >= 0 PSD) and M2 = [[1, 0, a2], [0, 1, a2], [a2, a2, 1]] with a2 = 2^(-1/4)
    # (M2^{o2} has eigenvalues [2, 1, 0] >= 0 PSD). Midpoint M = (M1 + M2)/2 has det(M^{o2}) = -0.139185 < 0!
    a2 = 2.0 ** (-0.25)
    M1 = np.ones((3, 3), dtype=float)
    M2 = np.array([[1.0, 0.0, a2], [0.0, 1.0, a2], [a2, a2, 1.0]], dtype=float)
    mid = 0.5 * (M1 + M2)
    m1_sq_eig = float(np.min(np.linalg.eigvalsh(M1 ** 2)))
    m2_sq_eig = float(np.min(np.linalg.eigvalsh(M2 ** 2)))
    s2_nonconv_det = float(np.linalg.det(mid ** 2))
    s2_nonconv_min_eig = float(np.min(np.linalg.eigvalsh(mid ** 2)))
    best_det = s2_nonconv_det
    best_me = s2_nonconv_min_eig
    best_pair = ([1.0, 1.0, 1.0], [0.0, a2, a2])
    # Also verify exact non-PSD witness for S_3^(2)
    a_mid = 0.7740
    M_s2_nonpsd = np.array([[1.0, a_mid, a_mid], [a_mid, 1.0, 0.0], [a_mid, 0.0, 1.0]])
    s2_nonpsd_eigM = float(np.min(np.linalg.eigvalsh(M_s2_nonpsd)))
    s2_nonpsd_eigM2 = float(np.min(np.linalg.eigvalsh(M_s2_nonpsd ** 2)))

    # 4. alpha=0.75 non-PSD witness from results.json
    w075 = data["section_1a_S_alpha"]["properties"]["0.75"]["non_PSD_witness"]
    Y075 = np.asarray(w075["witness_Y"], dtype=float)
    y075_min_entry = float(np.min(Y075))
    y075_min_eig = float(np.min(np.linalg.eigvalsh(Y075)))
    y075_pow_eig = float(np.min(np.linalg.eigvalsh(np.maximum(Y075, 0.0) ** (4.0 / 3.0))))

    # 5. alpha=0.50 & 0.75 signed counterexamples (M ⊗ P_2 negative)
    P2 = np.array([[1.0, -1.0], [-1.0, 1.0]])

    def check_signed_M_kron_P2(M: np.ndarray, alpha: float) -> dict[str, Any]:
        fa = np.sign(M) * (np.abs(M) ** alpha)
        eig_fa = float(np.min(np.linalg.eigvalsh(fa)))
        eig_M, vecs_M = np.linalg.eigh(M)
        v_neg = vecs_M[:, 0]
        vp = np.maximum(v_neg, 0.0)
        vn = np.maximum(-v_neg, 0.0)
        z = np.kron(vp, np.array([1.0, 0.0])) + np.kron(vn, np.array([0.0, 1.0]))
        quad = float(z @ np.kron(M, P2) @ z)
        fa_kron = np.sign(np.kron(M, P2)) * (np.abs(np.kron(M, P2)) ** alpha)
        eig_fa_kron = float(np.min(np.linalg.eigvalsh(fa_kron)))
        return {
            "shape": list(M.shape),
            "min_eig_f_alpha_M": eig_fa,
            "min_eig_M": float(eig_M[0]),
            "min_eig_f_alpha_M_kron_P2": eig_fa_kron,
            "z_min": float(np.min(z)),
            "zT_M_kron_P2_z": quad,
            "is_outside_COP": bool(eig_fa >= -1e-10 and quad < -1e-6),
        }

    # Verify saved witness_M for 0.75 directly
    w075_s = data["section_1b_S_tilde_alpha"]["properties"]["0.75"]["witness"]
    s_tilde_075_check = check_signed_M_kron_P2(np.asarray(w075_s["witness_M"], dtype=float), 0.75)

    # Note 0.50 witness_M is null in results.json; generate a fresh independent n=5 witness!
    w050 = data["section_1b_S_tilde_alpha"]["properties"]["0.50"]["witness"]
    s_tilde_050_check: dict[str, Any] = {
        "saved_witness_M_is_null": w050.get("witness_M") is None,
        "reported_min_eig_M": w050.get("min_eig_M"),
        "reported_kron_P2_viol": w050.get("Theorem1_M_kron_P2_violation"),
    }
    best_m050 = None
    best_quad050 = 0.0
    rng_s = np.random.default_rng(7)
    # Try Toeplitz rank-2 Y_ij = cos((i-j)*theta) on n=5, then random rank-2/3 PSD
    for theta in np.linspace(0.2, 1.5, 100):
        idx = np.arange(5)
        Y = np.cos((idx[:, None] - idx[None, :]) * theta)
        M = np.sign(Y) * (Y ** 2)
        me = float(np.min(np.linalg.eigvalsh(M)))
        if me < best_quad050:
            best_quad050 = me
            best_m050 = M
    if best_m050 is not None and best_quad050 < -1e-4:
        s_tilde_050_check["fresh_witness"] = check_signed_M_kron_P2(best_m050, 0.50)
    else:
        for _ in range(500):
            U = rng_s.normal(size=(5, 2))
            Y = U @ U.T
            d_inv = 1.0 / np.sqrt(np.diag(Y))
            Y = Y * d_inv[:, None] * d_inv[None, :]
            M = np.sign(Y) * (Y ** 2)
            me = float(np.min(np.linalg.eigvalsh(M)))
            if me < best_quad050:
                best_quad050 = me
                best_m050 = M
        assert best_m050 is not None
        s_tilde_050_check["fresh_witness"] = check_signed_M_kron_P2(best_m050, 0.50)
    s_tilde_050_check["is_outside_COP"] = s_tilde_050_check["fresh_witness"]["is_outside_COP"]

    # 6. Independent fresh alpha=1.50 signed M_eps kill
    eps = 0.05
    M_15 = np.eye(3) - (0.5 + eps) * (np.ones((3, 3)) - np.eye(3))
    f15_M = np.sign(M_15) * (np.abs(M_15) ** 1.5)
    s_tilde_150_check = {
        "ones_T_M_ones": float(np.ones(3) @ M_15 @ np.ones(3)),
        "min_eig_f15_M": float(np.min(np.linalg.eigvalsh(f15_M))),
    }

    # 7. Check headline numbers vs REPORT.md & gauntlet_reports
    h15_analysis = data["section_2_cp_asymmetric"]["H_alpha_C7_exact_analysis"]["by_alpha"]["1.50"]
    c7_h15 = float(h15_analysis["C7_d7_opt"])
    c7sq_lb = float(h15_analysis["C7sq_sqrt_LB"])
    gaunt = data["section_2_cp_asymmetric"]["gauntlet_reports"]["H_n_1.50_DNN_cap_S1.5"]
    g_total = int(gaunt["num_checks"])
    g_fail = int(gaunt["num_failed"])
    g_pass = g_total - g_fail
    report_checks = {
        "H15_C7_3.301886_in_REPORT": "3.301886" in rep_text,
        "H15_C7sq_3.307789_in_REPORT": "3.307789" in rep_text,
        "4_of_45_in_REPORT": "4/45" in rep_text,
        "H15_C7_matches_json": abs(c7_h15 - 3.301886) < 1e-5,
        "H15_C7sq_matches_json": abs(c7sq_lb - 3.307789) < 1e-5,
        "gauntlet_total": g_total,
        "gauntlet_pass": g_pass,
        "gauntlet_fail": g_fail,
        "gauntlet_matches_41_45": (g_total == 45 and g_pass == 41 and g_fail == 4),
    }

    ok = (
        abs(cubic_res) < 1e-14
        and tr_err < 1e-14
        and edge_max < 1e-14
        and theta_err < 1e-14
        and rank_c7 == 3
        and min_eig_c7 > -1e-14
        and abs(lam2_formula) < 1e-14
        and abs(lam2_rayleigh) < 1e-14
        and eig15_c5 > 0.0
        and eig15_cb7 > 0.0
        and eig15_c7 < -1e-3
        and best_det < -1e-4
        and s2_nonpsd_eigM < -1e-3
        and s2_nonpsd_eigM2 > 1e-3
        and y075_min_entry >= 0.0
        and y075_min_eig > -1e-10
        and y075_pow_eig < -1e-3
        and s_tilde_050_check.get("is_outside_COP") is True
        and s_tilde_075_check.get("is_outside_COP") is True
        and s_tilde_150_check["ones_T_M_ones"] < 0.0
        and s_tilde_150_check["min_eig_f15_M"] > 0.0
        and report_checks["H15_C7_matches_json"]
        and report_checks["H15_C7sq_matches_json"]
        and report_checks["gauntlet_matches_41_45"]
    )
    return {
        "status": "PASS" if ok else "FAIL",
        "X_lov_C7_identity": {
            "s": s,
            "cubic_residual": cubic_res,
            "theta_c7_exact": theta_c7_exact,
            "tr_err": tr_err,
            "edge_max": edge_max,
            "theta_err": theta_err,
            "rank": rank_c7,
            "min_eig": min_eig_c7,
            "min_entry": min_entry_c7,
            "lam2_Xsq_formula": lam2_formula,
            "lam2_Xsq_rayleigh": lam2_rayleigh,
            "min_eig_Xsq": float(eigs_c7_sq[0]),
        },
        "X_lov_power_1_5": {
            "theta_c5_sdp": th_c5,
            "theta_cbar7_sdp": th_cb7,
            "min_eig_C5_o15": eig15_c5,
            "min_eig_Cbar7_o15": eig15_cb7,
            "min_eig_C7_o15": eig15_c7,
        },
        "S2_nonconvexity_and_nonPSD": {
            "m1_sq_min_eig": m1_sq_eig,
            "m2_sq_min_eig": m2_sq_eig,
            "midpoint_det_M1_M2": s2_nonconv_det,
            "midpoint_min_eig_M1_M2": s2_nonconv_min_eig,
            "best_witness_det": best_det,
            "best_witness_min_eig": best_me,
            "best_pair": best_pair,
            "nonPSD_a0774_eigM": s2_nonpsd_eigM,
            "nonPSD_a0774_eigM2": s2_nonpsd_eigM2,
        },
        "S_075_nonPSD_witness": {
            "min_entry_Y": y075_min_entry,
            "min_eig_Y": y075_min_eig,
            "min_eig_Y_4_3": y075_pow_eig,
        },
        "S_tilde_050_witness": s_tilde_050_check,
        "S_tilde_075_witness_from_saved_matrix": s_tilde_075_check,
        "S_tilde_150_witness": s_tilde_150_check,
        "report_consistency": report_checks,
        "headline_values": {
            "H15_C7_d7_opt": c7_h15,
            "H15_C7sq_sqrt_LB": c7sq_lb,
            "gauntlet_H15": {"pass": g_pass, "fail": g_fail},
        },
    }


def verify_beta_f1c_generator() -> dict[str, Any]:
    res_path = CHUNK3_DIR / "beta_f1c_generator/results.json"
    data = json.loads(res_path.read_text(encoding="utf-8"))

    # 1. I_7 = {(i,i)} is an IS in C_7 ⊠ Cbar_7
    A_c7 = make_cycle_adj(7)
    A_cb7 = 1 - np.eye(7, dtype=int) - A_c7
    # Strong product adjacency: (u1,v1)~(u2,v2) iff (u1==u2 or A1[u1,u2]) and (v1==v2 or A2[v1,v2]) and not both eq
    diag_edges = 0
    for i in range(7):
        for j in range(i + 1, 7):
            if (A_c7[i, j] == 1) and (A_cb7[i, j] == 1):
                diag_edges += 1
    # Also check all 7 shifted diagonals
    shifted_ok = True
    for shift in range(7):
        for i in range(7):
            for j in range(i + 1, 7):
                u1, v1 = i, (i + shift) % 7
                u2, v2 = j, (j + shift) % 7
                if (u1 == u2 or A_c7[u1, u2]) and (v1 == v2 or A_cb7[v1, v2]):
                    shifted_ok = False

    s = 2.0 * math.cos(math.pi / 7.0)
    theta_c7 = 7.0 * s / (s + 2.0)
    r0_3020_prod = 0.3020 * theta_c7
    r0_301417_prod = 0.301417 * theta_c7
    inv_theta_c7 = 1.0 / theta_c7

    # 2. Analytic p_crit formula check
    graphs_exact = {
        "C_5": (5, 2, math.sqrt(5.0)),
        "C_7": (7, 3, theta_c7),
        "Petbar": (10, 2, 2.5),
        "G_27": (27, 6, 9.0),
    }
    p_crit_saved = data["phase2_non_decree_generators"]["p_crit_table"]
    p_crit_checks = {}
    p_crit_ok = True
    for gname, (n, alpha, th) in graphs_exact.items():
        pc = math.log(n / alpha) / math.log(n / th)
        saved = float(p_crit_saved[gname])
        err = abs(pc - saved)
        p_crit_checks[gname] = {"exact": pc, "saved": saved, "abs_err": err}
        if err > 1e-5:
            p_crit_ok = False

    # 3. Independent CLARABEL SDP for h_TH(C_7)(m) = max_{y in TH(C_7)} m^T y
    # Recall TH(C_7) = {y >= 0 : exists X >= 0 PSD, tr(X)=1, X_ij=0 on E(C_7), y_i = X_ii? No,
    # TH(G) = {y >= 0 : exists B PSD, B_ii = y_i, B_ij = 0 on E(G), B - yy^T PSD}, equivalently
    # for any c >= 0: max c^T y over y in TH(G) = vartheta(G, c) = max <sqrt(c)sqrt(c)^T, X> s.t. tr(X)=1, X>=0 PSD, X_E=0!
    # Wait: TH(G) = {y in R^n_+ : max_{w in TH(Gbar)} w^T y <= 1}, so by conic duality:
    # max_{y in TH(G)} m^T y = min {t : t^{-1} m in TH(Gbar)} = min {t : exists W PSD, W_ii = t, W_ij = 0 on E(Gbar), W - mm^T? Wait:
    # Lovasz theta of weighted graph (G, m): TH(G) = {y >= 0 : exists M PSD, M_00 = 1, M_0i = M_ii = y_i, M_ij = 0 on E(G)}.
    # Let's check exact Grötschel-Lovász-Schrijver formulation directly!
    def h_TH_C7(m_vec: list[float]) -> float:
        m = np.asarray(m_vec, dtype=float)
        M = cp.Variable((8, 8), symmetric=True)
        cons = [M >> 0, M[0, 0] == 1]
        for i in range(7):
            cons.append(M[0, i + 1] == M[i + 1, i + 1])
            cons.append(M[0, i + 1] >= 0)
        for i in range(7):
            for j in range(i + 1, 7):
                if A_c7[i, j]:
                    cons.append(M[i + 1, j + 1] == 0)
        prob = cp.Problem(cp.Maximize(m @ M[0, 1:]), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"h_TH status {prob.status}"
        return float(prob.value)

    top12 = data["phase1a_c7xcbar7_all_is_audit"]["pareto_maximal_top12"]
    h_checks = []
    # Check diagonal + first 2 non-diagonal Pareto-maximal tuples
    chosen = [top12[0]] + [t for t in top12 if t["m"] != [1, 1, 1, 1, 1, 1, 1]][:3]
    h_ok = True
    for rec in chosen:
        val = h_TH_C7(rec["m"])
        saved = float(rec["h_TH_C7"])
        err = abs(val - saved)
        h_checks.append({"m": rec["m"], "fresh_h_TH": val, "saved_h_TH": saved, "abs_err": err})
        if err > 1e-5:
            h_ok = False
        if rec["m"] != [1, 1, 1, 1, 1, 1, 1] and abs(val - 3.0) > 1e-5:
            h_ok = False

    ok = (
        diag_edges == 0
        and shifted_ok
        and r0_3020_prod > 1.0
        and r0_301417_prod <= 1.00001
        and p_crit_ok
        and h_ok
    )
    return {
        "status": "PASS" if ok else "FAIL",
        "I7_diag_edges": diag_edges,
        "all_7_shifted_diags_IS": shifted_ok,
        "inv_theta_C7": inv_theta_c7,
        "r0_03020_times_theta_C7": r0_3020_prod,
        "r0_0301417_times_theta_C7": r0_301417_prod,
        "p_crit_checks": p_crit_checks,
        "h_TH_C7_SDP_checks": h_checks,
    }


def load_code_words(path: pathlib.Path, q: int, d: int) -> np.ndarray:
    words = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        toks = re.split(r"[\s,]+", s)
        if len(toks) == d and all(t.isdigit() for t in toks):
            words.append([int(t) % q for t in toks])
    arr = np.asarray(words, dtype=np.int8)
    # Verify unique & independent set in C_q^d
    assert arr.ndim == 2 and arr.shape[1] == d
    return arr


def verify_is_code(words: np.ndarray, q: int) -> dict[str, Any]:
    M, d = words.shape
    # Check pairwise strong-product non-adjacency: exists coord with Lee distance >= 2
    n_conflicts = 0
    for i in range(M):
        diffs = np.abs(words[i + 1 :] - words[i])
        lee = np.minimum(diffs, q - diffs)
        max_lee = np.max(lee, axis=1)
        n_conflicts += int(np.sum(max_lee <= 1))
    return {"M": int(M), "d": int(d), "n_conflicts": n_conflicts}


def enumerate_c7_sq_orbits() -> tuple[int, dict[int, int], set[tuple[int, ...]]]:
    """Independent bitmask DFS enumeration of all IS of C_7^2 and their B_2 orbit counts."""
    n = 49
    adj = [0] * n
    for r1 in range(7):
        for c1 in range(7):
            u = 7 * r1 + c1
            m = 0
            for dr in (-1, 0, 1):
                for dc in (-1, 0, 1):
                    if dr == 0 and dc == 0:
                        continue
                    v = 7 * ((r1 + dr) % 7) + ((c1 + dc) % 7)
                    m |= 1 << v
            adj[u] = m

    # Orbit map for (dr, dc) in Z_7^2 under B_2
    orb_coords = [(0, 0), (0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    orb_idx = {c: idx for idx, c in enumerate(orb_coords)}
    # Precompute for each vertex u, its 8-orbit bitmasks? Better: compute counts incrementally using numpy after DFS
    # Actually 1.8M IS in pure Python with incremental 8-tuple counts is fast (~5-10s) using packed integer!
    # Pack 8 counts into 64 bits (8 bits per orbit, since max count <= 40 < 256).
    pair_shift = [[0] * n for _ in range(n)]
    for u in range(n):
        r1, c1 = divmod(u, 7)
        for v in range(u + 1, n):
            r2, c2 = divmod(v, 7)
            dr = min((r1 - r2) % 7, (r2 - r1) % 7)
            dc = min((c1 - c2) % 7, (c2 - c1) % 7)
            a, b = (dr, dc) if dr <= dc else (dc, dr)
            if (a, b) in orb_idx:
                pair_shift[u][v] = 1 << (8 * orb_idx[(a, b)])

    # For speed, accumulate pair counts using DFS with vertex-pair delta lookup.
    # For each (u, v) non-edge, pair contributes 2 to n_o (ordered pairs (u,v) and (v,u)), while diag contributes 1 to n_00.
    non_adj = [((1 << n) - 1) ^ adj[u] ^ (1 << u) for u in range(n)]
    counts_by_size: dict[int, int] = {}
    unique_by_size: dict[int, set[int]] = {}
    total_is = 0
    # Better: use numpy? No, pure-int bitmask DFS with 49 vertices using branch on lowest bit of rem:
    # Precompute delta[u] array? No, just maintain chosen list; for each newly added u, loop over chosen (~len<=10)
    # 1.8M * avg(5) = 9M integer adds — ~2 seconds in Python!
    # Optimize further: use recursion with explicit stack or function + local bindings.
    # Wait: even simpler, unpack into 10-vertex list!
    def dfs(rem: int, chosen: list[int], acc: int, sz: int) -> None:
        nonlocal total_is
        total_is += 1
        counts_by_size[sz] = counts_by_size.get(sz, 0) + 1
        s_set = unique_by_size.get(sz)
        if s_set is None:
            s_set = set()
            unique_by_size[sz] = s_set
        s_set.add(acc)
        while rem:
            lsb = rem & -rem
            u = lsb.bit_length() - 1
            rem ^= lsb
            ps_u = pair_shift[u]
            nacc = acc + 1  # diag (u,u) contributes +1 to orbit 0
            for w in chosen:
                nacc += 2 * ps_u[w] if u < w else 2 * pair_shift[w][u]
            chosen.append(u)
            dfs(rem & non_adj[u], chosen, nacc, sz + 1)
            chosen.pop()

    # Wait: 49 vertices has symmetry (Z_7^2 x B_2), wait without symmetry breaking 1.8M visits in Python takes ~1.5-3s.
    # To avoid recursion issues/time, fix u0=0 for non-empty? No, exact count without factor errors is nice; 1.8M is ~2s.
    # Wait — actually check how fast: symmetry-breaking by Z_7^2? For empty set count=1.
    # For non-empty set, translate minimum vertex? No, let every orbit be computed directly by fixing the lexicographically
    # smallest vertex to 0? Since every non-empty IS has a canonical representative containing 0? NO: translation can map ANY vertex u to 0,
    # giving |I| copies containing 0! So every IS of size k >= 1 gives EXACTLY k IS's containing vertex 0!
    # That shrinks DFS by a factor of ~49/5.6 ≈ 8.7x (only ~200k nodes, < 0.3 s!)!
    # Check: total_is = 1 + sum_{S containing 0} (49 / |S|)! And count_by_size[k] = (49 / k) * count_containing_0[k]!
    # And the set of orbit-count vectors of ALL IS of size k >= 1 is IDENTICAL to those containing 0 (since Z_7^2 preserves orbit counts!).
    counts_by_size[0] = 1
    unique_by_size[0] = {0}
    total_is = 1
    c0_by_size: dict[int, int] = {}

    def dfs0(rem: int, chosen: list[int], acc: int, sz: int) -> None:
        c0_by_size[sz] = c0_by_size.get(sz, 0) + 1
        s_set = unique_by_size.get(sz)
        if s_set is None:
            s_set = set()
            unique_by_size[sz] = s_set
        s_set.add(acc)
        while rem:
            lsb = rem & -rem
            u = lsb.bit_length() - 1
            rem ^= lsb
            ps_u = pair_shift[u]
            nacc = acc + 1
            for w in chosen:
                nacc += 2 * pair_shift[w][u]
            chosen.append(u)
            dfs0(rem & non_adj[u], chosen, nacc, sz + 1)
            chosen.pop()

    # Vertices > 0 non-adjacent to 0:
    dfs0(non_adj[0], [0], 1, 1)
    for sz, cnt0 in sorted(c0_by_size.items()):
        assert (49 * cnt0) % sz == 0
        cnt = (49 * cnt0) // sz
        counts_by_size[sz] = cnt
        total_is += cnt

    def unpack(packed: int) -> tuple[int, ...]:
        return tuple((packed >> (8 * i)) & 0xFF for i in range(8))

    all_vecs = {unpack(p) for sset in unique_by_size.values() for p in sset}
    return total_is, counts_by_size, all_vecs


def compute_real_code_2d_counts(words: np.ndarray, q: int = 7) -> np.ndarray:
    """Average exact 2D slice orbit counts n_o over all pairs of coords S and basepoints a."""
    M, d = words.shape
    orb_coords = [(0, 0), (0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    orb_idx = {c: idx for idx, c in enumerate(orb_coords)}
    total_counts = np.zeros(8, dtype=np.float64)
    n_slices = 0

    pairs = list(itertools.combinations(range(d), 2))
    # For each coord pair S=(i,j), group words by transverse coords a_bar = words[:, rest]
    # A codeword x lies in F_{S,a} iff for all k in rest, (a_k - x_k) mod q in {0, 1},
    # i.e., a_k in {x_k, (x_k + 1) mod q}.
    for i, j in pairs:
        rest = [k for k in range(d) if k not in (i, j)]
        # Map each transverse basepoint a to list of (x_i, x_j) points in F_{S,a}
        slices: dict[tuple[int, ...], list[tuple[int, int]]] = {}
        shifts = list(itertools.product((0, 1), repeat=d - 2))
        for row in words:
            pt = (int(row[i]), int(row[j]))
            base = tuple(int(row[k]) for k in rest)
            for sh in shifts:
                a = tuple((base[t] + sh[t]) % q for t in range(d - 2))
                slices.setdefault(a, []).append(pt)
        n_a = q ** (d - 2)
        n_slices += n_a
        for pts in slices.values():
            k = len(pts)
            total_counts[0] += k
            for p_i in range(k):
                r1, c1 = pts[p_i]
                for p_j in range(p_i + 1, k):
                    r2, c2 = pts[p_j]
                    dr = min((r1 - r2) % q, (r2 - r1) % q)
                    dc = min((c1 - c2) % q, (c2 - c1) % q)
                    ab = (dr, dc) if dr <= dc else (dc, dr)
                    idx = orb_idx.get(ab)
                    if idx is not None:
                        total_counts[idx] += 2.0
                    else:
                        raise AssertionError(f"Edge collision in 2D slice: {ab}")
    return total_counts / n_slices


def verify_alpha_a1_2d3d() -> dict[str, Any]:
    res_path = CHUNK3_DIR / "alpha_a1_2d3d/results.json"
    data = json.loads(res_path.read_text(encoding="utf-8"))

    # 1. Independent exact enumeration of C_7^2
    t0 = time.time()
    total_is, counts_by_size, all_vecs = enumerate_c7_sq_orbits()
    enum_s = round(time.time() - t0, 3)
    alpha_c7_sq = max(k for k, v in counts_by_size.items() if v > 0)
    size10_vecs = sorted(v for v in all_vecs if v[0] == 10)
    expected_size10 = sorted([
        (10, 10, 2, 30, 22, 4, 12, 10),
        (10, 12, 0, 28, 24, 4, 12, 10),
        (10, 10, 2, 32, 20, 2, 14, 10),
    ])

    # 2. Verify cut4 & cut5 on ALL 3,185 orbit vectors AND on d4_M108.txt & d5_M367.txt
    c4 = data["phase_w3w5"]["killing_facet_d4"]
    c5 = data["phase_w3w5"]["killing_facet_d5"]
    a4, b4 = np.asarray(c4["a_n_on_counts"], dtype=float), float(c4["b_n"])
    a5, b5 = np.asarray(c5["a_n_on_counts"], dtype=float), float(c5["b_n"])

    V = np.asarray(sorted(all_vecs), dtype=float)
    min_slack_cut4_poly = float(np.min(b4 - V @ a4))
    min_slack_cut5_poly = float(np.min(b5 - V @ a5))

    d4_words = load_code_words(SEEDS_DIR / "d4_M108.txt", 7, 4)
    d5_words = load_code_words(SEEDS_DIR / "d5_M367.txt", 7, 5)
    d4_is = verify_is_code(d4_words, 7)
    d5_is = verify_is_code(d5_words, 7)
    n4 = compute_real_code_2d_counts(d4_words, 7)
    n5 = compute_real_code_2d_counts(d5_words, 7)
    d4_cut4_slack = float(b4 - a4 @ n4)
    d4_cut5_slack = float(b5 - a5 @ n4)
    d5_cut4_slack = float(b4 - a4 @ n5)
    d5_cut5_slack = float(b5 - a5 @ n5)

    # 3. Check Farkas dual receipts & rho_max d=4..7
    farkas = data["phase_pure_2pt_p2_cert"]["highs_farkas_certificates"]
    farkas_ok = True
    farkas_summary = []
    for row in farkas:
        if row.get("base_feasible"):
            stat = float(row["max_stat_err"])
            l1 = float(row["L1_viol"])
            dlb = float(row["dual_LB"])
            farkas_summary.append(
                {
                    "d": row["d"],
                    "eff_only": row["eff_only"],
                    "L1_viol": l1,
                    "dual_LB": dlb,
                    "gap": abs(l1 - dlb),
                    "max_stat_err": stat,
                }
            )
            if stat > 1e-11 or abs(l1 - dlb) > 1e-8:
                farkas_ok = False

    rho_tbl = data["phase_w3w5"]["rho_max_no_b0_xp0"]
    # 4. Check compact_mix w>32 & negative b2 Fourier catch
    def extract_d5(runs: dict[str, Any], key: str) -> dict[str, Any]:
        r = runs.get(key, {})
        aud = r.get("audit", {})
        return {
            "status": r.get("status"),
            "Phi": r.get("Phi"),
            "E_edge": r.get("E_edge"),
            "w_gt_32": r.get("w_gt_32", aud.get("w_gt_32", aud.get("w_gt32"))),
            "P2_dist": r.get("P2_dist", aud.get("P2_dist", aud.get("p2_dist"))),
            "b2": r.get("b2", aud.get("b2", r.get("b_shells", aud.get("b_shells", {})))),
            "raw_audit_keys": sorted(k for k in aud.keys() if "b2" in k or "w" in k or "p2" in k.lower()),
        }

    # Extract exact compact_mix w_gt_32_frac_nz & negative b2 Fourier catch
    def get_d5_exact(r: dict[str, Any]) -> dict[str, Any]:
        return {
            "status": r.get("status"),
            "Phi": r.get("Phi"),
            "E_edge": r.get("E_edge"),
            "w_gt_32_frac_nz": r.get("w_gt_32_frac_nz"),
            "P2_L1_dist": r.get("P2_L1_dist"),
            "b2_shell": r.get("shells_frac_nz", {}).get("b2"),
            "min_dual_eig": r.get("min_dual_eig"),
            "duality_gap": r.get("duality_gap"),
        }

    d5_base_minE = data["phase_d5"]["runs"]["th_base"]["min_E_edge"]
    d5_ex = data["phase_d5_exact"]["runs"]
    compact_mix_summary = {
        "th_base_minE": {
            "status": d5_base_minE.get("status"),
            "w_gt_32_frac_nz": d5_base_minE.get("w_gt_32_frac_nz"),
            "P2_L1_dist": d5_base_minE.get("P2_L1_dist"),
            "b2_shell": d5_base_minE.get("shells_frac_nz", {}).get("b2"),
        },
        "th_2D_exact_minE": get_d5_exact(d5_ex["th_2D_exact_minE"]),
        "th_1D_2D_xyy_exact_minE": get_d5_exact(d5_ex["th_1D_2D_xyy_exact_minE"]),
        "331_base_minE": get_d5_exact(d5_ex["331_base_minE"]),
        "331_1D_2D_xyy_exact_minE": get_d5_exact(d5_ex["331_1D_2D_xyy_exact_minE"]),
        "330_1D_2D_xyy_exact_minE": get_d5_exact(d5_ex["330_1D_2D_xyy_exact_minE"]),
    }

    ok = (
        total_is == 1796859
        and len(all_vecs) == 3185
        and alpha_c7_sq == 10
        and size10_vecs == expected_size10
        and min_slack_cut4_poly >= -1e-11
        and min_slack_cut5_poly >= -1e-11
        and d4_is["n_conflicts"] == 0
        and d5_is["n_conflicts"] == 0
        and d4_cut4_slack >= -1e-11
        and d4_cut5_slack >= -1e-11
        and d5_cut4_slack >= -1e-11
        and d5_cut5_slack >= -1e-11
        and farkas_ok
    )
    return {
        "status": "PASS" if ok else "FAIL",
        "c7_sq_enum": {
            "elapsed_s": enum_s,
            "total_is": total_is,
            "unique_orbit_vecs": len(all_vecs),
            "alpha_c7_sq": alpha_c7_sq,
            "size10_vecs_match": size10_vecs == expected_size10,
            "size10_vecs": [list(v) for v in size10_vecs],
        },
        "facet_checks": {
            "min_slack_cut4_on_all_3185": min_slack_cut4_poly,
            "min_slack_cut5_on_all_3185": min_slack_cut5_poly,
            "d4_M108_is": d4_is,
            "d5_M367_is": d5_is,
            "d4_cut4_slack": d4_cut4_slack,
            "d4_cut5_slack": d4_cut5_slack,
            "d5_cut4_slack": d5_cut4_slack,
            "d5_cut5_slack": d5_cut5_slack,
        },
        "farkas_dual_receipts": farkas_summary,
        "rho_max_table_keys": list(rho_tbl.keys()) if isinstance(rho_tbl, dict) else type(rho_tbl).__name__,
        "compact_mix_summary": compact_mix_summary,
        "d5_exact_run_keys": list(d5_ex.keys()),
    }


def count_b4_s3_orbits() -> dict[str, int]:
    """Independent exact count of B_4 x S_3 orbits on (Z_7^4)^2."""
    q, d = 7, 4
    N = q**d  # 2401
    # Every vector in Z_7^d has a canonical B_d representative: replace x_i by min(x_i, q-x_i) and sort.
    # For 2-point orbits (xi_1 + xi_2 = 0 mod 7): canonical reps of Z_7^4 under B_4 with xi_1 != 0.
    p_reps = set()
    for v in itertools.product(range(q // 2 + 1), repeat=d):
        if any(v):
            p_reps.add(tuple(sorted(v)))
    n_p = len(p_reps)  # should be 34

    # For 3-point orbits: unordered triple {xi_1, xi_2, xi_3} with sum=0 and none zero, mod B_4.
    # Canonicalize each coord i in {0..d-1}: pair of (a_i, b_i) where a=xi_1, b=xi_2, c=-(a+b) mod q.
    # For each coord i, orbit of triple (a_i, b_i, c_i) under S_3 x Z_2 (negation mod q) -> compute min tuple over 12 symmetries.
    def canon_coord(a: int, b: int, c: int) -> tuple[int, int, int]:
        best = None
        for x, y, z in (
            (a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a)
        ):
            t1 = (x, y, z)
            t2 = ((q - x) % q, (q - y) % q, (q - z) % q)
            cand = t1 if t1 < t2 else t2
            if best is None or cand < best:
                best = cand
        return best  # type: ignore[return-value]

    # Wait: S_3 and global negation act SIMULTANEOUSLY on all 4 coordinates, while sign flip acts per coordinate!
    # So to canonicalize a 4-coord matrix (a, b, c), for each of the 6 S_3 perms pi, apply pi to all coords,
    # then for each coord choose min(col, -col mod q), then sort the 4 columns!
    def canon_triple_fast(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[tuple[int, int, int], ...]:
        c = tuple((-(a[i] + b[i])) % q for i in range(d))
        best = None
        for p in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
            cols = []
            for i in range(d):
                t = (a[i], b[i], c[i])
                x, y, z = t[p[0]], t[p[1]], t[p[2]]
                t1 = (x, y, z)
                t2 = ((q - x) % q, (q - y) % q, (q - z) % q)
                cols.append(t1 if t1 < t2 else t2)
            cols.sort()
            cand = tuple(cols)
            if best is None or cand < best:
                best = cand
        return best  # type: ignore[return-value]

    # Use Burnside's lemma on B_d x S_3 to count exact orbits on all 2401^2 = 5,764,801 pairs (a, b) with a, b in Z_7^4!
    # |B_4 x S_3| = (2^4 * 4!) * 6 = 384 * 6 = 2304.
    # For each g = (eps in {+-1}^4, sigma in S_4, pi in S_3), count fixed (a, b) in (Z_7^4)^2
    # where pi acts on (a, b, -(a+b)) in (Z_7^4)^3 via 2x2 matrix M_pi over F_7!
    M_s3 = [
        np.array([[1, 0], [0, 1]], dtype=int),        # id
        np.array([[0, 1], [1, 0]], dtype=int),        # (12)
        np.array([[1, 0], [-1, -1]], dtype=int),      # (23)
        np.array([[-1, -1], [0, 1]], dtype=int),      # (13)
        np.array([[0, 1], [-1, -1]], dtype=int),      # (123)
        np.array([[-1, -1], [1, 0]], dtype=int),      # (132)
    ]

    def mod7_rank_nullity(K: np.ndarray) -> int:
        # Gaussian elimination mod 7 on 8x8 matrix
        A = (K % 7).copy()
        n = A.shape[0]
        r = 0
        for col in range(n):
            piv = None
            for i in range(r, n):
                if A[i, col] != 0:
                    piv = i
                    break
            if piv is None:
                continue
            if piv != r:
                A[[r, piv]] = A[[piv, r]]
            inv = pow(int(A[r, col]), -1, 7)
            A[r] = (A[r] * inv) % 7
            for i in range(n):
                if i != r and A[i, col] != 0:
                    A[i] = (A[i] - A[i, col] * A[r]) % 7
            r += 1
        return n - r

    # Precompute cycle-type representatives of B_4 (only 20 conjugacy classes? Simpler: iterate all 384 elements of B_4;
    # 384 * 6 = 2304 tiny 8x8 mod-7 eliminations takes ~0.1 s!).
    # Wait: even simpler, signed permutation matrix P for (sigma, eps) -> K = kron(M_pi, P) - I_8!
    # Cache by cycle-type of B_4 signed perms? Actually 2304 calls of 8x8 elimination is super fast.
    total_fixed = 0
    total_fixed_no_zero = 0  # exclude a=0 or b=0 or a+b=0
    I8 = np.eye(8, dtype=int)
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product((1, -1), repeat=d):
            P = np.zeros((d, d), dtype=int)
            for i in range(d):
                P[i, perm[i]] = signs[i]
            for M in M_s3:
                K = (np.kron(M, P) - I8) % 7
                nul = mod7_rank_nullity(K)
                total_fixed += 7**nul
    total_orbits = total_fixed // (384 * 6)
    # 2-point orbits: a=0 or b=0 or a+b=0 -> mapped by S_3 to (0, x, -x), stabilized by S_2 = {id, (23)} on 2-pt,
    # so orbits equal B_4 orbits on Z_7^4 \ {0}, which is n_p = 34! Plus (0,0,0) = 1 DC orbit.
    # Therefore 3-point orbits = total_orbits - 1 - n_p!
    n_t = total_orbits - 1 - n_p
    return {
        "N_sq": N * N,
        "total_orbits_burnside": total_orbits,
        "n_dc": 1,
        "n_p_2pt": n_p,
        "n_t_3pt": n_t,
    }


def verify_alpha_dnn_admm() -> dict[str, Any]:
    adir = CHUNK3_DIR / "alpha_dnn_admm"
    res = json.loads((adir / "results.json").read_text(encoding="utf-8"))
    ph3 = json.loads((adir / "phase3_results.json").read_text(encoding="utf-8"))
    cert = json.loads((adir / "cert_results.json").read_text(encoding="utf-8"))
    cert3300 = json.loads((adir / "cert_3300_results.json").read_text(encoding="utf-8"))

    # 1. Burnside exact orbit count
    orbits = count_b4_s3_orbits()

    # 2. Witness calibrations
    wc = res["calibrations"]["witness_checks"]
    witness_summary = {}
    witness_ok = True
    for name in ("C5_2_M5", "C5_4_kf_M25", "C7_3_M33", "C7_4_M108"):
        w = wc.get(name, {})
        worst = w.get("worst_slack", w.get("min_slack"))
        if worst is None:
            # Find minimum numeric slack-like field
            nums = [
                float(v)
                for k, v in w.items()
                if isinstance(v, (int, float)) and ("min_" in k or "worst" in k)
            ]
            worst = min(nums) if nums else None
        witness_summary[name] = {
            "worst_slack": worst,
            "max_abs_edge3": w.get("max_abs_edge3"),
            "max_adj_err": w.get("max_adj_err"),
            "keys": list(w.keys()),
        }
        if worst is not None and float(worst) < -1e-10:
            witness_ok = False

    # 3. Certification receipts
    def pull_cert(d: dict[str, Any]) -> dict[str, Any]:
        return {
            "status": d.get("status"),
            "primal_value": d.get("primal_value", d.get("max_p1_primal")),
            "dual_value": d.get("dual_value", d.get("max_p1_dual_ub")),
            "E_edge": d.get("E_edge"),
            "Phi": d.get("Phi"),
            "min_dual_eig": d.get("min_dual_eig"),
            "max_eq_residual": d.get("max_eq_residual"),
            "duality_gap": d.get("duality_gap"),
            "infeasible_certified": d.get("infeasible_E0_certified", d.get("infeasible_A1_certified")),
        }

    c_3310 = pull_cert(cert["P4_3310_base_minE"])
    c_3305 = pull_cert(cert["P4_3305_cuts_minE"])
    c_c73 = pull_cert(cert["C7_3_330_max_A1_p1"])
    c_3300 = pull_cert(cert3300["min_E_result"])
    c_3300["infeasible_certified"] = cert3300["infeasible_E0_certified"]

    # Check exact M values: rho^4
    M_3310 = 3.310**4
    M_3305 = 3.305**4
    M_3300 = 3.300**4

    certs_ok = (
        c_3310["status"] == "optimal"
        and float(c_3310["min_dual_eig"]) > 0
        and float(c_3310["duality_gap"]) < 1e-7
        and float(c_3310["dual_value"]) > 0.005
        and c_3305["status"] == "optimal"
        and float(c_3305["min_dual_eig"]) > 0
        and float(c_3305["duality_gap"]) < 1e-7
        and float(c_3305["dual_value"]) > 0.008
        and float(c_c73["min_dual_eig"]) > 0
        and float(c_c73["dual_value"]) < -0.32
        and c_3300["infeasible_certified"] is False
    )

    # 4. Check npz finiteness
    npz_info = {}
    npz_ok = True
    for name in ("p4_330_admm_z.npz", "phase3_z.npz", "z_3300_cert_cuts.npz"):
        with np.load(adir / name, allow_pickle=False) as z:
            bad = sum(
                int(np.sum(~np.isfinite(z[k])))
                for k in z.files
                if np.issubdtype(z[k].dtype, np.number)
            )
            npz_info[name] = {"n_arrays": len(z.files), "non_finite": bad}
            if bad > 0:
                npz_ok = False

    ok = (
        orbits["N_sq"] == 5764801
        and orbits["total_orbits_burnside"] == 3669
        and orbits["n_p_2pt"] == 34
        and orbits["n_t_3pt"] == 3634
        and witness_ok
        and certs_ok
        and npz_ok
    )
    return {
        "status": "PASS" if ok else "FAIL",
        "b4_s3_orbits": orbits,
        "witness_calibrations": witness_summary,
        "certifications": {
            "C7_3_330_max_A1_p1": c_c73,
            "P4_3310_base_minE": {**c_3310, "M": M_3310},
            "P4_3305_cuts_minE": {**c_3305, "M": M_3305},
            "P4_3300_cuts_minE": {**c_3300, "M": M_3300},
        },
        "npz_checks": npz_info,
        "phase3_keys": list(ph3.keys()),
    }


def rerun_script_isolated(
    team: str, rel_script: str, target_json_expr: str
) -> dict[str, Any]:
    """Run a team script fresh in a subprocess, redirecting ONLY results.json output into gamma_verifier/."""
    script_path = CHUNK3_DIR / team / rel_script
    saved_json_path = CHUNK3_DIR / team / "results.json"
    rerun_out = OUT_DIR / f"rerun_{team}_results.json"

    pre_hash = sha256_file(saved_json_path)
    launcher = f"""
import pathlib
script_path = pathlib.Path({str(script_path)!r})
rerun_out = pathlib.Path({str(rerun_out)!r})
src = script_path.read_text(encoding="utf-8")
old = {target_json_expr!r}
new = f"out_path = __import__('pathlib').Path({str(rerun_out)!r})"
assert src.count(old) == 1, f"Expected 1 occurrence of {{old!r}}, got {{src.count(old)}}"
src = src.replace(old, new, 1)
ns = {{"__name__": "__main__", "__file__": str(script_path)}}
exec(compile(src, str(script_path), "exec"), ns)
"""
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    t0 = time.time()
    proc = subprocess.run(
        [PYTHON_BIN, "-B", "-W", "error", "-c", launcher],
        cwd=str(script_path.parent),
        env=env,
        capture_output=True,
        text=True,
    )
    elapsed = round(time.time() - t0, 3)
    post_hash = sha256_file(saved_json_path)
    untouched = pre_hash == post_hash
    res: dict[str, Any] = {
        "team": team,
        "rc": proc.returncode,
        "elapsed_s": elapsed,
        "stderr": proc.stderr[-2000:],
        "stdout_tail": proc.stdout[-1000:],
        "saved_results_untouched": untouched,
        "rerun_json_exists": rerun_out.exists(),
    }
    if proc.returncode == 0 and rerun_out.exists() and untouched:
        saved = json.loads(saved_json_path.read_text(encoding="utf-8"))
        fresh = json.loads(rerun_out.read_text(encoding="utf-8"))
        diffs = compare_key_metrics(team, saved, fresh)
        res["metric_diffs"] = diffs
        res["status"] = "PASS" if (proc.stderr == "" and diffs["all_match"]) else "FAIL"
    else:
        res["status"] = "FAIL"
    return res


def compare_key_metrics(team: str, saved: dict[str, Any], fresh: dict[str, Any]) -> dict[str, Any]:
    checks: list[dict[str, Any]] = []
    if team == "beta_f1c_generator":
        pairs = [
            ("VARTHETA_C7", saved["constants"]["VARTHETA_C7"], fresh["constants"]["VARTHETA_C7"], 1e-6),
            ("VARTHETA_CBAR7", saved["constants"]["VARTHETA_CBAR7"], fresh["constants"]["VARTHETA_CBAR7"], 1e-6),
            ("dfs_nodes", saved["phase1a_c7xcbar7_all_is_audit"]["dfs_nodes"], fresh["phase1a_c7xcbar7_all_is_audit"]["dfs_nodes"], 0),
            ("num_canonical_m", saved["phase1a_c7xcbar7_all_is_audit"]["num_canonical_m"], fresh["phase1a_c7xcbar7_all_is_audit"]["num_canonical_m"], 0),
            ("num_pareto_maximal_m", saved["phase1a_c7xcbar7_all_is_audit"]["num_pareto_maximal_m"], fresh["phase1a_c7xcbar7_all_is_audit"]["num_pareto_maximal_m"], 0),
            ("p_crit_C5", saved["phase2_non_decree_generators"]["p_crit_table"]["C_5"], fresh["phase2_non_decree_generators"]["p_crit_table"]["C_5"], 1e-6),
            ("p_crit_C7", saved["phase2_non_decree_generators"]["p_crit_table"]["C_7"], fresh["phase2_non_decree_generators"]["p_crit_table"]["C_7"], 1e-6),
            ("p_crit_G27", saved["phase2_non_decree_generators"]["p_crit_table"]["G_27"], fresh["phase2_non_decree_generators"]["p_crit_table"]["G_27"], 1e-6),
        ]
        # Compare shrunk sweep escape counts & stab violations
        for r0 in ("0.301000", "0.302000", "0.306000", "0.308000"):
            s_r = saved["phase1c_closure_shrunk_sweep"][r0]
            f_r = fresh["phase1c_closure_shrunk_sweep"][r0]
            pairs.append((f"shrunk_{r0}_stab_viol", s_r.get("stab_violations", 0), f_r.get("stab_violations", 0), 0))
            pairs.append((f"shrunk_{r0}_pair_viol", s_r.get("pair_violations", 0), f_r.get("pair_violations", 0), 0))
        for name, a, b, tol in pairs:
            diff = abs(float(a) - float(b))
            checks.append({"metric": name, "saved": a, "fresh": b, "diff": diff, "ok": diff <= tol})
    elif team == "beta_cp_subcones":
        sa = saved["section_2_cp_asymmetric"]["H_alpha_C7_exact_analysis"]
        fa = fresh["section_2_cp_asymmetric"]["H_alpha_C7_exact_analysis"]
        pairs = [
            ("k2_eig_sq_norm", sa["algebraic_X_lov_C7"]["k2_eig_X_lov_C7_sq_normalized"], fa["algebraic_X_lov_C7"]["k2_eig_X_lov_C7_sq_normalized"], 1e-12),
            ("H15_C7_d7_opt", sa["by_alpha"]["1.50"]["C7_d7_opt"], fa["by_alpha"]["1.50"]["C7_d7_opt"], 1e-5),
            ("H15_C7sq_sqrt_LB", sa["by_alpha"]["1.50"]["C7sq_sqrt_LB"], fa["by_alpha"]["1.50"]["C7sq_sqrt_LB"], 1e-5),
            ("H14_C7_d7_opt", sa["by_alpha"]["1.40"]["C7_d7_opt"], fa["by_alpha"]["1.40"]["C7_d7_opt"], 1e-5),
            ("S2_C5", saved["section_1a_S_alpha"]["graph_table_core13"]["2.00"]["C_5"], fresh["section_1a_S_alpha"]["graph_table_core13"]["2.00"]["C_5"], 1e-4),
            ("S2_C7", saved["section_1a_S_alpha"]["graph_table_core13"]["2.00"]["C_7"], fresh["section_1a_S_alpha"]["graph_table_core13"]["2.00"]["C_7"], 1e-4),
            ("S075_C5", saved["section_1a_S_alpha"]["graph_table_core13"]["0.75"]["C_5"], fresh["section_1a_S_alpha"]["graph_table_core13"]["0.75"]["C_5"], 1e-4),
            ("S2_slice_det", saved["section_1a_S_alpha"]["properties"]["2.00"]["slice_convexity"]["worst_mid_eig_or_det"], fresh["section_1a_S_alpha"]["properties"]["2.00"]["slice_convexity"]["worst_mid_eig_or_det"], 1e-4),
            ("S_tilde_15_C7", saved["section_1b_S_tilde_alpha"]["slice_dual_table_core13"]["1.50"]["C_7"], fresh["section_1b_S_tilde_alpha"]["slice_dual_table_core13"]["1.50"]["C_7"], 1e-5),
        ]
        for name, a, b, tol in pairs:
            diff = abs(float(a) - float(b))
            checks.append({"metric": name, "saved": a, "fresh": b, "diff": diff, "ok": diff <= tol})
    return {"all_match": all(c["ok"] for c in checks), "checks": checks}


def check_git_isolation() -> dict[str, Any]:
    proc = subprocess.run(
        [
            "git",
            "-C",
            str(REPO_ROOT),
            "status",
            "--short",
            "--",
            "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/",
            "research/campaigns.json",
            "research/README.md",
            "research/08_open_exploration/README.md",
            "ShannonC7/",
            "papers/",
            "RESULTS.md",
        ],
        capture_output=True,
        text=True,
    )
    pycache_dirs = sorted(
        str(p.relative_to(CAMPAIGN_DIR))
        for p in CAMPAIGN_DIR.rglob("__pycache__")
        if p.is_dir()
    )
    return {
        "status": "PASS" if (proc.returncode == 0 and len(pycache_dirs) == 0) else "FAIL",
        "git_status_protected": proc.stdout.strip().splitlines(),
        "pycache_dirs": pycache_dirs,
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    t_start = time.time()
    print("[1/6] Inventory, AST, compile, JSON/NPZ finiteness...", flush=True)
    inv = check_inventory_and_ast()
    print(f"  -> {inv['status']} ({inv['n_py']} py, {inv['n_json']} json, {inv['n_npz']} npz, {len(inv['pycache_dirs'])} pycache)", flush=True)

    print("[2/6] Spot-check Beta-CP-Closed-Subcones...", flush=True)
    bcp = verify_beta_cp_subcones()
    print(f"  -> {bcp['status']} (lam2_sq={bcp['X_lov_C7_identity']['lam2_Xsq_rayleigh']:.2e}, C7_o15={bcp['X_lov_power_1_5']['min_eig_C7_o15']:.6f})", flush=True)

    print("[3/6] Spot-check Beta-F1c-Generator...", flush=True)
    bf1 = verify_beta_f1c_generator()
    print(f"  -> {bf1['status']} (diag_edges={bf1['I7_diag_edges']}, 0.302*th={bf1['r0_03020_times_theta_C7']:.6f})", flush=True)

    print("[4/6] Spot-check Alpha-A1-2D3D (incl. independent C_7^2 enum & real codes)...", flush=True)
    aa1 = verify_alpha_a1_2d3d()
    print(f"  -> {aa1['status']} (IS={aa1['c7_sq_enum']['total_is']}, vecs={aa1['c7_sq_enum']['unique_orbit_vecs']}, d4_c4={aa1['facet_checks']['d4_cut4_slack']:.5f}, d5_c5={aa1['facet_checks']['d5_cut5_slack']:.5f})", flush=True)

    print("[5/6] Spot-check Alpha-DNN-ADMM (incl. exact Burnside B_4 x S_3 count)...", flush=True)
    adnn = verify_alpha_dnn_admm()
    print(f"  -> {adnn['status']} (orbits={adnn['b4_s3_orbits']['total_orbits_burnside']}, t={adnn['b4_s3_orbits']['n_t_3pt']})", flush=True)

    print("[6/6] Fresh isolated reruns of beta_f1c_generator & beta_cp_subcones...", flush=True)
    rr_f1c = rerun_script_isolated("beta_f1c_generator", "script.py", 'out_path = OUT_DIR / "results.json"')
    print(f"  -> beta_f1c_generator: {rr_f1c['status']} (rc={rr_f1c['rc']}, {rr_f1c['elapsed_s']}s, untouched={rr_f1c['saved_results_untouched']})", flush=True)
    rr_cp = rerun_script_isolated("beta_cp_subcones", "script.py", 'out_path = OUT_DIR / "results.json"')
    print(f"  -> beta_cp_subcones: {rr_cp['status']} (rc={rr_cp['rc']}, {rr_cp['elapsed_s']}s, untouched={rr_cp['saved_results_untouched']})", flush=True)

    iso = check_git_isolation()
    overall = (
        "PASS"
        if all(
            x["status"] == "PASS"
            for x in (inv, bcp, bf1, aa1, adnn, rr_f1c, rr_cp, iso)
        )
        else "FAIL"
    )

    report = {
        "verifier": "Gamma-Verifier",
        "chunk": "chunk3",
        "overall_status": overall,
        "total_elapsed_s": round(time.time() - t_start, 3),
        "inventory_and_ast": inv,
        "beta_cp_subcones": bcp,
        "beta_f1c_generator": bf1,
        "alpha_a1_2d3d": aa1,
        "alpha_dnn_admm": adnn,
        "fresh_reruns": {
            "beta_f1c_generator": rr_f1c,
            "beta_cp_subcones": rr_cp,
        },
        "isolation": iso,
    }
    REPORT_PATH.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"\nOVERALL: {overall} -> {REPORT_PATH}", flush=True)


if __name__ == "__main__":
    main()
