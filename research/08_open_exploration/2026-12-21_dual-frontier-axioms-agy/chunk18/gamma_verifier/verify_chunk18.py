#!/usr/bin/env python3
"""Independent zero-shared-code Gamma-Verifier audit for Chunk 18.

Strictly single-threaded, lightweight (<50 MB RAM), zero multiprocessing,
zero dense N>500 matrices, zero imports from any Chunk 18 team folder.
"""
from __future__ import annotations

import ast
import hashlib
import itertools
import json
import math
import os
import pathlib
import py_compile
import subprocess
import tempfile
import time
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = pathlib.Path(__file__).resolve().parent
C18 = HERE.parent
REPO = C18.parents[3]
REPORT_JSON = HERE / "gamma_chunk18_report.json"
REPORT_MD = HERE / "REPORT.md"

PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
TEAMS = [
    "alpha_fiber_zero_obstruction",
    "beta_nonlinear_poly_corner",
]
SAFE_ENV = {
    **os.environ,
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
    "CUDA_VISIBLE_DEVICES": "",
    "PYTHONDONTWRITEBYTECODE": "1",
}


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def load_strict_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_hygiene() -> dict[str, Any]:
    py_files = sorted(C18.rglob("*.py"))
    json_files = sorted(C18.rglob("*.json"))
    bad_suffixes = {".pyc", ".dylib", ".so", ".o", ".a", ".c", ".npz", ".npy", ".log", ".stdout"}
    stray = []
    for p in sorted(C18.rglob("*")):
        rel = str(p.relative_to(C18))
        if p.name == "__pycache__" or p.suffix in bad_suffixes or " 2." in p.name or " 3." in p.name:
            stray.append(rel)
    compile_fail = []
    ast_bad = []
    with tempfile.TemporaryDirectory() as td:
        for idx, p in enumerate(py_files):
            try:
                py_compile.compile(str(p), cfile=os.path.join(td, f"mod_{idx}.pyc"), doraise=True)
            except Exception as e:
                compile_fail.append(f"{p.relative_to(C18)}: {e}")
            tree = ast.parse(p.read_text(encoding="utf-8"))
            for node in ast.walk(tree):
                if isinstance(node, ast.keyword) and node.arg == "allow_nan":
                    if isinstance(node.value, ast.Constant) and node.value.value is True:
                        ast_bad.append(f"{p.relative_to(C18)}: allow_nan=True")
                if isinstance(node, ast.keyword) and node.arg == "time_limit":
                    ast_bad.append(f"{p.relative_to(C18)}: time_limit")
                if isinstance(node, ast.Import):
                    for al in node.names:
                        if al.name == "multiprocessing" or al.name.startswith("multiprocessing."):
                            ast_bad.append(f"{p.relative_to(C18)}: import {al.name}")
                if isinstance(node, ast.ImportFrom):
                    if node.module and (node.module == "multiprocessing" or "ProcessPool" in node.module):
                        ast_bad.append(f"{p.relative_to(C18)}: from {node.module}")
    json_fail = []
    for p in json_files:
        try:
            load_strict_json(p)
        except Exception as e:
            json_fail.append(f"{p.relative_to(C18)}: {e}")
    gs = subprocess.run(
        ["git", "status", "--porcelain"],
        cwd=str(REPO),
        env=SAFE_ENV,
        capture_output=True,
        text=True,
        check=True,
    )
    protected_prefixes = (
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk1/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk16/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk17/",
        "research/campaigns.json",
        "ShannonC7/",
        "papers/",
        "RESULTS.md",
        "research/02_discovery_stages/",
        "research/05_exact_theta_stages/",
    )
    violations = []
    for line in gs.stdout.splitlines():
        if not line.strip():
            continue
        code = line[:2]
        path_part = line[3:]
        if any(path_part.startswith(px) for px in protected_prefixes) and code != "??":
            violations.append(line)
    ok = (not stray) and (not compile_fail) and (not json_fail) and (not ast_bad) and (not violations)
    return {
        "pass": ok,
        "py_count": len(py_files),
        "json_count": len(json_files),
        "stray_files": stray,
        "compile_fail": compile_fail,
        "json_fail": json_fail,
        "ast_violations": ast_bad,
        "tracked_isolation_violations": violations,
    }


def run_verify_only_checks() -> dict[str, Any]:
    out = {}
    all_ok = True
    for team in TEAMS:
        tdir = C18 / team
        rjson = tdir / "results.json"
        h0 = sha256_file(rjson)
        t0 = time.perf_counter()
        proc = subprocess.run(
            [PYTHON, "-B", "-W", "error", str(tdir / "script.py"), "--verify-only"],
            cwd=str(tdir),
            env=SAFE_ENV,
            capture_output=True,
            text=True,
        )
        dt = time.perf_counter() - t0
        h1 = sha256_file(rjson)
        ok = (proc.returncode == 0) and (h0 == h1) and (not proc.stderr.strip())
        all_ok = all_ok and ok
        out[team] = {
            "pass": ok,
            "returncode": proc.returncode,
            "elapsed_s": round(dt, 3),
            "sha256_before": h0,
            "sha256_after": h1,
            "sha256_unchanged": (h0 == h1),
            "stdout_tail": proc.stdout.strip().splitlines()[-2:] if proc.stdout.strip() else [],
            "stderr_tail": proc.stderr.strip().splitlines()[-5:] if proc.stderr.strip() else [],
        }
    return {"pass": all_ok, "teams": out}


def _check_gd1_pairwise(pts: list[tuple[int, ...]], q: int) -> tuple[bool, int, int]:
    if len(set(pts)) != len(pts):
        return False, -1, -1
    sp_bad = 0
    h1_bad = 0
    for i in range(len(pts)):
        u = pts[i]
        for j in range(i + 1, len(pts)):
            v = pts[j]
            diff = 0
            sp = True
            for a, b in zip(u, v):
                df = abs(a - b) % q
                if df != 0:
                    diff += 1
                if min(df, q - df) > 1:
                    sp = False
            if sp:
                sp_bad += 1
            if diff == 1:
                h1_bad += 1
    return (sp_bad == 0 and h1_bad == 0), sp_bad, h1_bad


def verify_alpha_independent() -> dict[str, Any]:
    res = load_strict_json(C18 / "alpha_fiber_zero_obstruction/results.json")
    checks: dict[str, Any] = {}
    all_ok = True

    # 1. Verify all saved G_d^{(1)} witnesses pairwise from scratch (max M=351 -> 61k pairs, < 15 ms!)
    for label, row in [
        ("G_2_1", res["part_b_exact_proofs"]["G_2_1"]),
        ("G_3_le_2", res["part_b_exact_proofs"]["G_3_le_2_pigeonhole"]),
        ("G_3_1_ILS", res["part_c_ils_lower_bounds"]["G_3_1"]),
        ("G_4_1_ILS", res["part_c_ils_lower_bounds"]["G_4_1"]),
        ("G_5_1_ILS", res["part_c_ils_lower_bounds"]["G_5_1"]),
    ]:
        pts = [tuple(p) for p in row["witness"]]
        ok, sp, h1 = _check_gd1_pairwise(pts, 7)
        if label == "G_3_le_2":
            # Also verify no H=2 pairs
            h2 = sum(
                1
                for i in range(len(pts))
                for j in range(i + 1, len(pts))
                if sum(1 for a, b in zip(pts[i], pts[j]) if a != b) <= 2
            )
            ok = ok and (h2 == 0) and (len(pts) == 7)
        checks[label] = {"pass": ok, "size": len(pts), "sp": sp, "h1": h1}
        all_ok = all_ok and ok

    # 2. Independent exact G_2^{(1)} MILP via pairwise edge list
    verts = list(itertools.product(range(7), repeat=2))
    rows, cols = [], []
    r = 0
    for i in range(49):
        for j in range(i + 1, 49):
            u, v = verts[i], verts[j]
            sp = all(min(abs(a - b), 7 - abs(a - b)) <= 1 for a, b in zip(u, v))
            h1 = sum(1 for a, b in zip(u, v) if a != b) == 1
            if sp or h1:
                rows.extend([r, r])
                cols.extend([i, j])
                r += 1
    A = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, 49))
    sol = milp(c=-np.ones(49), integrality=np.ones(49, dtype=np.int8), bounds=Bounds(0, 1), constraints=LinearConstraint(A, -np.inf, np.ones(r)))
    g2_exact = int(round(-sol.fun))
    ok_g2 = (g2_exact == 7)
    checks["G_2_1_exact_milp_ind"] = {"pass": ok_g2, "alpha": g2_exact}
    all_ok = all_ok and ok_g2

    # 3. Verify Turan floors & extracted cores d<=5
    turan_ok = True
    for name, cr in res["part_a_h1_free_cores"].items():
        m_orig = int(cr["M_orig"])
        m_free = int(cr["M_free"])
        d = int(cr["d"])
        if m_free < math.ceil(m_orig / (2 * d + 1)) or cr["max_deg_H1"] > 2 * d:
            turan_ok = False
        if cr["subcode"] is not None:
            ok_sub, _, _ = _check_gd1_pairwise([tuple(p) for p in cr["subcode"]], 7)
            if not ok_sub or len(cr["subcode"]) != m_free:
                turan_ok = False
    checks["turan_and_cores"] = {"pass": turan_ok}
    all_ok = all_ok and turan_ok

    # 4. Independent C_5^4 linear [4, 2, 3]_5 MDS check across all 625 matrices
    valid, mds = 0, 0
    for a, b, c, dc in itertools.product(range(5), repeat=4):
        min_dh = 5
        sp_ok = True
        for u in range(5):
            for v in range(5):
                if u == 0 and v == 0:
                    continue
                pt = (u, v, (a * u + b * v) % 5, (c * u + dc * v) % 5)
                dh = sum(1 for x in pt if x != 0)
                if dh < min_dh:
                    min_dh = dh
                if all(min(x, 5 - x) <= 1 for x in pt):
                    sp_ok = False
        if sp_ok:
            valid += 1
            if min_dh >= 3:
                mds += 1
    rep_d = res["part_d_c5_mds_control"]
    ok_mds = (valid == rep_d["valid_C5_4_IS"]) and (mds == rep_d["MDS_H2_free_dH_ge_3"])
    checks["c5_4_mds_ind"] = {"pass": ok_mds, "valid": valid, "mds": mds}
    all_ok = all_ok and ok_mds

    return {"pass": all_ok, "checks": checks}


def _build_h8_ind() -> np.ndarray:
    qr = {(x * x) % 17 for x in range(1, 17)}
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    A = np.zeros((8, 8), dtype=np.int8)
    for i in range(8):
        for j in range(8):
            if i != j and ((s8[i] - s8[j]) % 17) not in qr:
                A[i, j] = 1
    return A


def verify_beta_independent() -> dict[str, Any]:
    res = load_strict_json(C18 / "beta_nonlinear_poly_corner/results.json")
    h8 = _build_h8_ind()
    hb8 = (1 - h8 - np.eye(8, dtype=np.int8)).astype(np.int8)
    c7 = np.zeros((7, 7), dtype=np.int8)
    for i in range(7):
        c7[i, (i + 1) % 7] = c7[(i + 1) % 7, i] = 1
    cb7 = (1 - c7 - np.eye(7, dtype=np.int8)).astype(np.int8)

    # 1. Verify every reported co-homomorphism f: Hbar_8 -> Cbar_7
    cohom_ok = True
    for row in res["part_a_poset_and_h8_seam"]["H_8_seam"]["top_cohom_pushforwards"]:
        f = row["f"]
        for i in range(8):
            for j in range(i + 1, 8):
                if hb8[i, j] == 1:
                    if f[i] == f[j] or cb7[f[i], f[j]] != 1:
                        cohom_ok = False

    # 2. Verify H_8 x Hbar_8 diagonal IS size 8
    prod = np.kron(h8 + np.eye(8, dtype=np.int8), hb8 + np.eye(8, dtype=np.int8)) - np.eye(64, dtype=np.int8)
    diag_ok = True
    for i in range(8):
        for j in range(i + 1, 8):
            if prod[i * 8 + i, j * 8 + j] != 0:
                diag_ok = False

    # 3. Verify Calderon C_{geo,0.5} C_5^2 failure & G_27 positive control
    c5sq_sum = math.sqrt(5.0 / 4.0)
    g27_geo = math.sqrt(9.0 * 7.0)
    pb = res["part_b_nonlinear_corners"]
    ok_geo = (
        abs(c5sq_sum - float(pb["Calderon_C_geo_theta"]["C5_sq_TH_STABo_failure_theta_05"])) < 1e-12
        and abs(g27_geo - float(pb["Calderon_C_geo_theta"]["G27_positive_control_theta_05"])) < 1e-12
        and (c5sq_sum > 1.0)
        and (g27_geo < 9.0)
        and (pb["C_Mink_p_STAB_to_TH"]["any_beats_vartheta_C7"] is False)
        and (res["any_candidate_passes_all_3_gates"] is False)
    )
    ok = cohom_ok and diag_ok and ok_geo
    return {
        "pass": ok,
        "cohoms_valid": cohom_ok,
        "h8_hb8_diag_is_8_valid": diag_ok,
        "c5sq_geo05_sum": c5sq_sum,
        "g27_geo05": g27_geo,
        "mink_none_beat_vt": (pb["C_Mink_p_STAB_to_TH"]["any_beats_vartheta_C7"] is False),
    }


def main() -> None:
    t0 = time.perf_counter()
    sections = {
        "hygiene": check_hygiene(),
        "verify_only": run_verify_only_checks(),
        "math_alpha_fiber_zero_obstruction": verify_alpha_independent(),
        "math_beta_nonlinear_poly_corner": verify_beta_independent(),
    }
    failed = [k for k, v in sections.items() if not v.get("pass", False)]
    overall = len(failed) == 0
    dt = round(time.perf_counter() - t0, 3)
    report = {
        "chunk": 18,
        "verifier": "Gamma-Chunk18-Lightweight-SingleThread",
        "overall_pass": overall,
        "failed_sections": failed,
        "elapsed_s": dt,
        "sections": sections,
    }
    REPORT_JSON.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    md_lines = [
        "# Gamma-Verifier Report — Chunk 18",
        "",
        f"- **Overall:** `{'PASS' if overall else 'FAIL'}`",
        f"- **Failed sections:** `{failed}`",
        f"- **Elapsed:** `{dt} s` (single-threaded, zero shared code)",
        f"- **Report JSON:** `gamma_chunk18_report.json`",
        "",
    ]
    REPORT_MD.write_text("\n".join(md_lines), encoding="utf-8")
    print(f"OVERALL: {'PASS' if overall else 'FAIL'} | failed={failed} | elapsed={dt}s")
    if not overall:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
