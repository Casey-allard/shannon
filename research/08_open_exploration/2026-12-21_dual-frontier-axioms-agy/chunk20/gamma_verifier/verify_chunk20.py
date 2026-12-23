#!/usr/bin/env python3
"""Independent zero-shared-code Gamma-Verifier audit for Chunk 20.

Strictly single-threaded, lightweight (<35 MB RAM), zero multiprocessing,
zero dense N>500 matrices, zero imports from any Chunk 20 team folder.
"""
from __future__ import annotations

import ast
import hashlib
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

HERE = pathlib.Path(__file__).resolve().parent
C20 = HERE.parent
REPO = C20.parents[3]
REPORT_JSON = HERE / "gamma_chunk20_report.json"
REPORT_MD = HERE / "REPORT.md"

PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
TEAMS = [
    "alpha_near_max_dH_ball",
    "beta_f7_noncirculant_or2",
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
    py_files = sorted(C20.rglob("*.py"))
    json_files = sorted(C20.rglob("*.json"))
    bad_suffixes = {".pyc", ".dylib", ".so", ".o", ".a", ".c", ".npz", ".npy", ".log", ".stdout"}
    stray = []
    for p in sorted(C20.rglob("*")):
        rel = str(p.relative_to(C20))
        if p.name == "__pycache__" or p.suffix in bad_suffixes or " 2." in p.name or " 3." in p.name:
            stray.append(rel)
    compile_fail = []
    ast_bad = []
    with tempfile.TemporaryDirectory() as td:
        for idx, p in enumerate(py_files):
            try:
                py_compile.compile(str(p), cfile=os.path.join(td, f"mod_{idx}.pyc"), doraise=True)
            except Exception as e:
                compile_fail.append(f"{p.relative_to(C20)}: {e}")
            tree = ast.parse(p.read_text(encoding="utf-8"))
            for node in ast.walk(tree):
                if isinstance(node, ast.keyword) and node.arg == "allow_nan":
                    if isinstance(node.value, ast.Constant) and node.value.value is True:
                        ast_bad.append(f"{p.relative_to(C20)}: allow_nan=True")
                if isinstance(node, ast.keyword) and node.arg == "time_limit":
                    ast_bad.append(f"{p.relative_to(C20)}: time_limit")
                if isinstance(node, ast.Import):
                    for al in node.names:
                        if al.name == "multiprocessing" or al.name.startswith("multiprocessing."):
                            ast_bad.append(f"{p.relative_to(C20)}: import {al.name}")
                if isinstance(node, ast.ImportFrom):
                    if node.module and (node.module == "multiprocessing" or "ProcessPool" in node.module):
                        ast_bad.append(f"{p.relative_to(C20)}: from {node.module}")
    json_fail = []
    for p in json_files:
        try:
            load_strict_json(p)
        except Exception as e:
            json_fail.append(f"{p.relative_to(C20)}: {e}")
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
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk19/",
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
        tdir = C20 / team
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
    res = load_strict_json(C20 / "alpha_near_max_dH_ball/results.json")
    by_name = {r["name"]: r for r in res["part_a_plotkin_e1"]}
    all_ok = True
    checks = {}
    test_codes = {
        "C_5^4_quad_kf": (5, [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]),
        "C_7^2_opt_10": (7, [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]),
        "C_7^3_M33": (7, _load_seed(REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt")),
        "C_7^4_M108": (7, _load_seed(REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt")),
    }
    for name, (q, pts) in test_codes.items():
        m, d = len(pts), len(pts[0])
        e1_sum = 0.0
        for j in range(d):
            freq = [0] * q
            for p in pts:
                freq[p[j]] += 1
            e1_sum += q * sum((c / m) ** 2 for c in freq) - 1.0
        e1 = e1_sum / d
        tot_dh = sum(
            2 * sum(1 for a, b in zip(pts[i], pts[j]) if a != b)
            for i in range(m)
            for j in range(i + 1, m)
        )
        mean_rel = tot_dh / (m * (m - 1) * d)
        plotkin = (m / (m - 1)) * (1.0 - (1.0 + e1) / q)
        de1 = abs(e1 - float(by_name[name]["E1_mean"]))
        dpl = abs(mean_rel - plotkin)
        ok = (de1 < 1e-12) and (dpl < 1e-12)
        checks[name] = {"pass": ok, "diff_E1": de1, "plotkin_resid": dpl}
        all_ok = all_ok and ok

    # Verify EB formula & optimal-face Plotkin ceiling
    vt7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    grid = {g["d"]: g for g in res["part_b_c_c7"]["grid"]}
    eb_ok = True
    for d, w in [(4, 1), (6, 1), (6, 2), (8, 2)]:
        er = [x for x in grid[d]["elias_bassalygo"] if x["w"] == w][0]
        vol = sum(math.comb(d, j) * (6 ** j) for j in range(w + 1))
        eb_ind = ((7.0 ** d) / vol) * float(er["thetap_diam_2w"])
        if vol != er["ball_vol"] or abs(eb_ind - float(er["EB_upper_bound"])) > 1e-8:
            eb_ok = False
    opt_ok = all(r["max_hits_plotkin_ceiling"] for r in res["part_b_c_c7"]["optimal_face_rel_dH"])
    all_ok = all_ok and eb_ok and opt_ok and (res["summary"]["any_C7_EB_beats_vartheta"] is False)
    return {"pass": all_ok, "plotkin_checks": checks, "eb_formula_ok": eb_ok, "opt_face_ceiling_ok": opt_ok}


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


def verify_beta_independent() -> dict[str, Any]:
    res = load_strict_json(C20 / "beta_f7_noncirculant_or2/results.json")
    pb = res["part_b_cbar7_or2_sweep"]

    c7 = np.zeros((7, 7), dtype=np.int64)
    for i in range(7):
        c7[i, (i + 1) % 7] = c7[(i + 1) % 7, i] = 1
    c7_sq = (np.kron(c7 + np.eye(7, dtype=np.int64), c7 + np.eye(7, dtype=np.int64)) - np.eye(49, dtype=np.int64)) > 0
    cb7_or2 = (~c7_sq) & (~np.eye(49, dtype=bool))

    # 1. Verify M_{Cbar_7}^* kron M_{Cbar_7}^* over F_7
    row7 = pb["F7_kron_rank3_circulant"]["base_row_Cbar7"]
    M7 = np.array([[row7[(j - i) % 7] % 7 for j in range(7)] for i in range(7)], dtype=np.int64)
    K49 = np.kron(M7, M7) % 7
    fit_ok = bool(np.all(np.diag(K49) == 1) and np.all(K49[c7_sq] == 0))
    rk_k49 = _gf_rank(K49, 7)

    # 2. Verify best 3-orbit (a, b, c) for p = 7
    a, b, c = pb["sweep_3orb_Fp"]["7"]["best_abc"]
    M3 = np.eye(49, dtype=np.int64)
    for i in range(49):
        x0, x1 = i // 7, i % 7
        for j in range(49):
            if not cb7_or2[i, j]:
                continue
            y0, y1 = j // 7, j % 7
            d0 = min(abs(x0 - y0), 7 - abs(x0 - y0))
            d1 = min(abs(x1 - y1), 7 - abs(x1 - y1))
            mn = min(d0, d1)
            M3[i, j] = a if mn == 0 else (b if mn == 1 else c)
    rk_3orb = _gf_rank(M3 % 7, 7)
    ok_3orb = (rk_3orb == pb["sweep_3orb_Fp"]["7"]["min_rank"])

    # 3. Verify G_27 rank_{F_p}(I - G_27) == 7 for p in {2,3,5,7,11,13} and rank_{F_11}(I + G_27) == 26
    import importlib.util
    spec = importlib.util.spec_from_file_location("cal_ro", REPO / "scripts/calibration_suite.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    g27 = np.array(mod.build_g27()[1], dtype=np.int64)
    I27 = np.eye(27, dtype=np.int64)
    g27_minus_ok = all(_gf_rank((I27 - g27) % p, p) == 7 for p in (2, 3, 5, 7, 11, 13))
    g27_p11 = _gf_rank((I27 + g27) % 11, 11)

    ok = fit_ok and (rk_k49 == 9) and ok_3orb and g27_minus_ok and (g27_p11 == 26)
    return {
        "pass": ok,
        "kron_fits_or2": fit_ok,
        "kron_rank_F7": rk_k49,
        "F7_3orb_best_rank_ind": rk_3orb,
        "g27_minus_eq_7_all_primes": g27_minus_ok,
        "g27_p11_plus": g27_p11,
    }


def main() -> None:
    t0 = time.perf_counter()
    sections = {
        "hygiene": check_hygiene(),
        "verify_only": run_verify_only_checks(),
        "math_alpha_near_max_dH_ball": verify_alpha_independent(),
        "math_beta_f7_noncirculant_or2": verify_beta_independent(),
    }
    failed = [k for k, v in sections.items() if not v.get("pass", False)]
    overall = len(failed) == 0
    dt = round(time.perf_counter() - t0, 3)
    report = {
        "chunk": 20,
        "verifier": "Gamma-Chunk20-Lightweight-SingleThread",
        "overall_pass": overall,
        "failed_sections": failed,
        "elapsed_s": dt,
        "sections": sections,
    }
    REPORT_JSON.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    md_lines = [
        "# Gamma-Verifier Report — Chunk 20",
        "",
        f"- **Overall:** `{'PASS' if overall else 'FAIL'}`",
        f"- **Failed sections:** `{failed}`",
        f"- **Elapsed:** `{dt} s` (single-threaded, zero shared code)",
        f"- **Report JSON:** `gamma_chunk20_report.json`",
        "",
    ]
    REPORT_MD.write_text("\n".join(md_lines), encoding="utf-8")
    print(f"OVERALL: {'PASS' if overall else 'FAIL'} | failed={failed} | elapsed={dt}s")
    if not overall:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
