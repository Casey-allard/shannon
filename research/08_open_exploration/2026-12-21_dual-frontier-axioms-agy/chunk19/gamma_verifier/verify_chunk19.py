#!/usr/bin/env python3
"""Independent zero-shared-code Gamma-Verifier audit for Chunk 19.

Strictly single-threaded, lightweight (<35 MB RAM), zero multiprocessing,
zero dense N>500 matrices, zero imports from any Chunk 19 team folder.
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
from scipy.optimize import linprog

HERE = pathlib.Path(__file__).resolve().parent
C19 = HERE.parent
REPO = C19.parents[3]
REPORT_JSON = HERE / "gamma_chunk19_report.json"
REPORT_MD = HERE / "REPORT.md"

PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
TEAMS = [
    "alpha_linear_radius_dH",
    "beta_non_th_base_axioms",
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
    py_files = sorted(C19.rglob("*.py"))
    json_files = sorted(C19.rglob("*.json"))
    bad_suffixes = {".pyc", ".dylib", ".so", ".o", ".a", ".c", ".npz", ".npy", ".log", ".stdout"}
    stray = []
    for p in sorted(C19.rglob("*")):
        rel = str(p.relative_to(C19))
        if p.name == "__pycache__" or p.suffix in bad_suffixes or " 2." in p.name or " 3." in p.name:
            stray.append(rel)
    compile_fail = []
    ast_bad = []
    with tempfile.TemporaryDirectory() as td:
        for idx, p in enumerate(py_files):
            try:
                py_compile.compile(str(p), cfile=os.path.join(td, f"mod_{idx}.pyc"), doraise=True)
            except Exception as e:
                compile_fail.append(f"{p.relative_to(C19)}: {e}")
            tree = ast.parse(p.read_text(encoding="utf-8"))
            for node in ast.walk(tree):
                if isinstance(node, ast.keyword) and node.arg == "allow_nan":
                    if isinstance(node.value, ast.Constant) and node.value.value is True:
                        ast_bad.append(f"{p.relative_to(C19)}: allow_nan=True")
                if isinstance(node, ast.keyword) and node.arg == "time_limit":
                    ast_bad.append(f"{p.relative_to(C19)}: time_limit")
                if isinstance(node, ast.Import):
                    for al in node.names:
                        if al.name == "multiprocessing" or al.name.startswith("multiprocessing."):
                            ast_bad.append(f"{p.relative_to(C19)}: import {al.name}")
                if isinstance(node, ast.ImportFrom):
                    if node.module and (node.module == "multiprocessing" or "ProcessPool" in node.module):
                        ast_bad.append(f"{p.relative_to(C19)}: from {node.module}")
    json_fail = []
    for p in json_files:
        try:
            load_strict_json(p)
        except Exception as e:
            json_fail.append(f"{p.relative_to(C19)}: {e}")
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
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk18/",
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
        tdir = C19 / team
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


def _load_seed(path: pathlib.Path) -> list[tuple[int, ...]]:
    pts = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        toks = line.replace("(", " ").replace(")", " ").replace("[", " ").replace("]", " ").replace(",", " ").split()
        if len(toks) == 1 and toks[0].isdigit():
            pts.append(tuple(int(ch) for ch in toks[0]))
        else:
            pts.append(tuple(int(t) for t in toks))
    return pts


def verify_alpha_independent() -> dict[str, Any]:
    res = load_strict_json(C19 / "alpha_linear_radius_dH/results.json")
    by_name = {r["name"]: r for r in res["part_a_real_code_distributions"]}

    # 1. Pure Python pairwise Hamming histograms on 4 codes
    checks_hist = {}
    all_ok = True
    test_codes = {
        "C_5^4_quad_kf": [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)],
        "C_7^2_opt_10": [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)],
        "C_7^3_M33": _load_seed(REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"),
        "C_7^4_M108": _load_seed(REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"),
    }
    for name, pts in test_codes.items():
        m = len(pts)
        d = len(pts[0])
        cnt = [0] * (d + 1)
        cnt[0] = m
        for i in range(m):
            u = pts[i]
            for j in range(i + 1, m):
                dh = sum(1 for a, b in zip(u, pts[j]) if a != b)
                cnt[dh] += 2
        ak = [c / m for c in cnt]
        diff = max(abs(ak[k] - by_name[name]["a_k"][k]) for k in range(d + 1))
        ok = diff < 1e-12
        checks_hist[name] = {"pass": ok, "max_abs_diff": diff}
        all_ok = all_ok and ok

    # 2. Independent spot-check of vartheta'(G_d^{(<=r)}) for d=2(r=1:7), d=3(r=1,r=2), d=4(r=2:49)
    vt7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    grid = {g["d"]: g for g in res["part_b_c7_delsarte"]["grid"]}
    spots = [
        (2, 1, 7.0, 1e-6),
        (3, 1, 35.92280044668886, 1e-5),
        (3, 2, 7.0, 1e-6),
        (4, 2, 49.0, 1e-5),
    ]
    spot_out = {}
    for d, r, expected, tol in spots:
        row = [x for x in grid[d]["radii"] if x["r"] == r][0]
        diff = abs(float(row["thetap_G_d_r"]) - expected)
        b_lov = sum(math.comb(d, j) * ((vt7 - 1.0) ** j) for j in range(1, r + 1))
        pi_ind = (1.0 + b_lov) * float(row["thetap_G_d_r"]) / (vt7 ** d)
        ok = (diff < tol) and (abs(pi_ind - float(row["Pi_CW_product"])) < 1e-9)
        spot_out[f"d{d}_r{r}"] = {"pass": ok, "val": row["thetap_G_d_r"], "expected": expected, "diff": diff}
        all_ok = all_ok and ok

    return {"pass": all_ok, "hist_checks": checks_hist, "spot_checks": spot_out}


def _gf_rank(mat: np.ndarray, p: int) -> int:
    A = (mat.copy() % p).astype(np.int64)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] % p != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, p)
        A[r] = (A[r] * inv) % p
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


def _circ(row: list[int], p: int) -> np.ndarray:
    n = len(row)
    return np.array([[row[(j - i) % n] % p for j in range(n)] for i in range(n)], dtype=np.int64)


def verify_beta_independent() -> dict[str, Any]:
    res = load_strict_json(C19 / "beta_non_th_base_axioms/results.json")
    pa = res["part_a_non_th_h8_triangle"]
    pb = res["part_b_char_p_and_f7_audit"]

    # 1. Verify unique Hbar_8 -> Cbar_7 co-homomorphism
    qr = {(x * x) % 17 for x in range(1, 17)}
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    h8 = np.array([[1 if (i != j and ((s8[i] - s8[j]) % 17) not in qr) else 0 for j in range(8)] for i in range(8)], dtype=np.int8)
    hb8 = (1 - h8 - np.eye(8, dtype=np.int8)).astype(np.int8)
    c7 = np.zeros((7, 7), dtype=np.int8)
    for i in range(7):
        c7[i, (i + 1) % 7] = c7[(i + 1) % 7, i] = 1
    cb7 = (1 - c7 - np.eye(7, dtype=np.int8)).astype(np.int8)
    f = pa["unique_cohom_Hbar8_to_Cbar7"]
    cohom_ok = True
    for i in range(8):
        for j in range(i + 1, 8):
            if hb8[i, j] == 1 and (f[i] == f[j] or cb7[f[i], f[j]] != 1):
                cohom_ok = False

    # 2. Verify exhaustive F_7 circulant minrk & oblique idempotents on C_7 (49) & Cbar_7 (2,401)
    min_c7 = 7
    id_c7 = 0
    for a in range(7):
        for b in range(7):
            M = _circ([1, a, 0, 0, 0, 0, b], 7)
            rk = _gf_rank(M, 7)
            if rk < min_c7:
                min_c7 = rk
            if np.array_equal((M @ M) % 7, M):
                id_c7 += 1

    min_cb7 = 7
    id_cb7 = 0
    for a, b, c, d in itertools.product(range(7), repeat=4):
        M = _circ([1, 0, a, b, c, d, 0], 7)
        rk = _gf_rank(M, 7)
        if rk < min_cb7:
            min_cb7 = rk
        if np.array_equal((M @ M) % 7, M):
            id_cb7 += 1

    # 3. Verify G_27 rank_{F_2}(I + G_27) == 7
    import importlib.util
    spec = importlib.util.spec_from_file_location("cal_ro", REPO / "scripts/calibration_suite.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    g27 = np.array(mod.build_g27()[1], dtype=np.int64)
    g27_rk = _gf_rank((np.eye(27, dtype=np.int64) + g27) % 2, 2)

    cm = pb["circulant_minrk_Fp"]
    fi = pb["F7_oblique_idempotents"]
    ok = (
        cohom_ok
        and min_c7 == cm["C_7_asym"]["7"]
        and min_cb7 == cm["Cbar_7_asym_p_le_7"]["7"]
        and id_c7 == fi["C_7_count_of_49"]
        and id_cb7 == fi["Cbar_7_count_of_2401"]
        and g27_rk == 7
        and res["any_candidate_passes_all_3_gates"] is False
    )
    return {
        "pass": ok,
        "cohom_valid": cohom_ok,
        "F7_circ_minrk_C7": min_c7,
        "F7_circ_minrk_Cbar7": min_cb7,
        "F7_idemp_C7": id_c7,
        "F7_idemp_Cbar7": id_cb7,
        "g27_rank_f2": g27_rk,
    }


def main() -> None:
    t0 = time.perf_counter()
    sections = {
        "hygiene": check_hygiene(),
        "verify_only": run_verify_only_checks(),
        "math_alpha_linear_radius_dH": verify_alpha_independent(),
        "math_beta_non_th_base_axioms": verify_beta_independent(),
    }
    failed = [k for k, v in sections.items() if not v.get("pass", False)]
    overall = len(failed) == 0
    dt = round(time.perf_counter() - t0, 3)
    report = {
        "chunk": 19,
        "verifier": "Gamma-Chunk19-Lightweight-SingleThread",
        "overall_pass": overall,
        "failed_sections": failed,
        "elapsed_s": dt,
        "sections": sections,
    }
    REPORT_JSON.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    md_lines = [
        "# Gamma-Verifier Report — Chunk 19",
        "",
        f"- **Overall:** `{'PASS' if overall else 'FAIL'}`",
        f"- **Failed sections:** `{failed}`",
        f"- **Elapsed:** `{dt} s` (single-threaded, zero shared code)",
        f"- **Report JSON:** `gamma_chunk19_report.json`",
        "",
    ]
    REPORT_MD.write_text("\n".join(md_lines), encoding="utf-8")
    print(f"OVERALL: {'PASS' if overall else 'FAIL'} | failed={failed} | elapsed={dt}s")
    if not overall:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
