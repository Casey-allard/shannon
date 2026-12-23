#!/usr/bin/env python3
"""Independent zero-shared-code Gamma-Verifier audit for Chunk 21.

Strictly single-threaded, lightweight (<35 MB RAM), zero multiprocessing,
zero dense N>500 matrices, zero imports from any Chunk 21 team folder.
"""
from __future__ import annotations

import ast
import hashlib
import importlib.util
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

HERE = pathlib.Path(__file__).resolve().parent
C21 = HERE.parent
REPO = C21.parents[3]
REPORT_JSON = HERE / "gamma_chunk21_report.json"
REPORT_MD = HERE / "REPORT.md"

PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
TEAMS = [
    "alpha_weight2_and_oa_strength",
    "beta_f13_splitting_prime_audit",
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


def write_strict_json(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_hygiene() -> dict[str, Any]:
    py_files = sorted(C21.rglob("*.py"))
    json_files = sorted(C21.rglob("*.json"))
    bad_suffixes = {".pyc", ".dylib", ".so", ".o", ".a", ".c", ".npz", ".npy", ".log", ".stdout"}
    stray = []
    for p in sorted(C21.rglob("*")):
        rel = str(p.relative_to(C21))
        if p.name == "__pycache__" or p.suffix in bad_suffixes or " 2." in p.name or " 3." in p.name:
            stray.append(rel)
    compile_fail = []
    ast_bad = []
    with tempfile.TemporaryDirectory() as td:
        for idx, p in enumerate(py_files):
            try:
                py_compile.compile(str(p), cfile=os.path.join(td, f"mod_{idx}.pyc"), doraise=True)
            except Exception as e:
                compile_fail.append(f"{p.relative_to(C21)}: {e}")
            tree = ast.parse(p.read_text(encoding="utf-8"))
            for node in ast.walk(tree):
                if isinstance(node, ast.keyword) and node.arg == "allow_nan":
                    if isinstance(node.value, ast.Constant) and node.value.value is True:
                        ast_bad.append(f"{p.relative_to(C21)}: allow_nan=True")
                if isinstance(node, ast.keyword) and node.arg == "time_limit":
                    ast_bad.append(f"{p.relative_to(C21)}: time_limit")
                if isinstance(node, ast.Import):
                    for al in node.names:
                        if al.name == "multiprocessing" or al.name.startswith("multiprocessing."):
                            ast_bad.append(f"{p.relative_to(C21)}: import {al.name}")
                if isinstance(node, ast.ImportFrom):
                    if node.module and (node.module == "multiprocessing" or "ProcessPool" in node.module):
                        ast_bad.append(f"{p.relative_to(C21)}: from {node.module}")
    json_fail = []
    for p in json_files:
        try:
            load_strict_json(p)
        except Exception as e:
            json_fail.append(f"{p.relative_to(C21)}: {e}")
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
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk20/",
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
    ok = not (stray or compile_fail or ast_bad or json_fail or violations)
    return {
        "pass": ok,
        "py_count": len(py_files),
        "json_count": len(json_files),
        "stray": stray,
        "compile_fail": compile_fail,
        "ast_bad": ast_bad,
        "json_fail": json_fail,
        "protected_violations": violations,
    }


def check_verify_only() -> dict[str, Any]:
    out: dict[str, Any] = {}
    all_ok = True
    for team in TEAMS:
        tdir = C21 / team
        jpath = tdir / "results.json"
        spath = tdir / "script.py"
        before = sha256_file(jpath)
        proc = subprocess.run(
            [PYTHON, "-B", "-W", "error", str(spath), "--verify-only"],
            cwd=str(REPO),
            env=SAFE_ENV,
            capture_output=True,
            text=True,
        )
        after = sha256_file(jpath)
        ok = (proc.returncode == 0) and (before == after)
        all_ok = all_ok and ok
        out[team] = {
            "pass": ok,
            "returncode": proc.returncode,
            "sha256_before": before,
            "sha256_after": after,
            "unchanged": before == after,
            "stderr": proc.stderr.strip(),
        }
    return {"pass": all_ok, "teams": out}


def _read_seed(path: pathlib.Path) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        toks = s.replace("(", " ").replace(")", " ").replace("[", " ").replace("]", " ").replace(",", " ").split()
        if len(toks) == 1 and toks[0].isdigit():
            pts.append(tuple(int(c) for c in toks[0]))
        else:
            pts.append(tuple(int(t) for t in toks))
    return pts


def _fftn_shells(pts: list[tuple[int, ...]], q: int, d: int) -> dict[str, float]:
    grid = np.zeros((q,) * d, dtype=np.float64)
    for p in pts:
        grid[p] = 1.0
    m = float(len(pts))
    spec = np.fft.fftn(grid) / m
    ps = np.abs(spec) ** 2
    assert abs(float(ps[(0,) * d]) - 1.0) < 1e-12
    # Compute weight of each multi-index via grid of non-zero flags
    totals = {1: 0.0, 2: 0.0, 3: 0.0}
    for idx in itertools.product(range(q), repeat=d):
        w = sum(1 for v in idx if v != 0)
        if w in totals:
            totals[w] += float(ps[idx])
    p_tot = float(np.sum(ps) - 1.0)
    return {
        "T1": totals[1],
        "T2": totals[2],
        "T3": totals[3],
        "P_tot": p_tot,
    }


def check_alpha_independent() -> dict[str, Any]:
    res = load_strict_json(C21 / "alpha_weight2_and_oa_strength" / "results.json")
    by_name = {r["name"]: r for r in res["part_a_fourier_shells"]}

    cal_path = REPO / "scripts/calibration_suite.py"
    spec = importlib.util.spec_from_file_location("cal_gamma_ro", cal_path)
    assert spec is not None and spec.loader is not None
    cal_mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cal_mod)

    cases = [
        ("C_5^4_lin", 5, 4, [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)]),
        ("C_5^4_quad_kf", 5, 4, [tuple(int(x) for x in p) for p in cal_mod.c5_nonlinear_keyed_flat_4d()]),
        ("C_7^2_opt_10", 7, 2, [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]),
        ("C_7^3_M33", 7, 3, _read_seed(REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt")),
        ("C_7^4_M108", 7, 4, _read_seed(REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt")),
    ]

    checks = {}
    max_err = 0.0
    all_ok = True
    for name, q, d, pts in cases:
        fft_res = _fftn_shells(pts, q, d)
        rep = by_name[name]
        errs = {k: abs(fft_res[k] - rep[k]) for k in ("T1", "T2", "T3", "P_tot")}
        code_max = max(errs.values())
        max_err = max(max_err, code_max)
        ok = code_max < 1e-11
        all_ok = all_ok and ok
        checks[name] = {"pass": ok, "fft_shells": fft_res, "max_abs_diff": code_max}

    # Verify d=2,3 optimal-face exclusion explanation: real P_tot > Lovasz opt-face P_tot
    vt7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    d2_gt = by_name["C_7^2_opt_10"]["P_tot"] > (7.0 ** 2) / (vt7 ** 2) - 1.0
    d3_gt = by_name["C_7^3_M33"]["P_tot"] > (7.0 ** 3) / (vt7 ** 3) - 1.0
    all_ok = all_ok and d2_gt and d3_gt
    return {
        "pass": all_ok,
        "max_abs_diff_fftn": max_err,
        "codes_checked": checks,
        "d2_d3_Ptot_exceeds_opt_face": {"d2": d2_gt, "d3": d3_gt},
    }


def _rank_mod_p(rows: list[list[int]], p: int) -> int:
    # Completely independent pure-Python list-based Gaussian elimination over F_p
    a = [[x % p for x in r] for r in rows]
    nr = len(a)
    nc = len(a[0])
    rank = 0
    for col in range(nc):
        piv = -1
        for i in range(rank, nr):
            if a[i][col] != 0:
                piv = i
                break
        if piv < 0:
            continue
        a[rank], a[piv] = a[piv], a[rank]
        inv = pow(a[rank][col], p - 2, p)
        a[rank] = [(v * inv) % p for v in a[rank]]
        for i in range(nr):
            if i != rank and a[i][col] != 0:
                fac = a[i][col]
                a[i] = [(a[i][j] - fac * a[rank][j]) % p for j in range(nc)]
        rank += 1
    return rank


def check_beta_independent() -> dict[str, Any]:
    res = load_strict_json(C21 / "beta_f13_splitting_prime_audit" / "results.json")

    # Build C_7, Cbar_7, C_7^2 independently
    c7 = [[1 if (i - j) % 7 in (1, 6) else 0 for j in range(7)] for i in range(7)]
    cb7 = [[1 if (i != j and c7[i][j] == 0) else 0 for j in range(7)] for i in range(7)]
    c7_sq = [
        [
            1 if (u != v and (u // 7 == v // 7 or c7[u // 7][v // 7] == 1) and (u % 7 == v % 7 or c7[u % 7][v % 7] == 1)) else 0
            for v in range(49)
        ]
        for u in range(49)
    ]

    # 1. Check x^3 - x^2 - 2x + 1 splits into 3 distinct roots for p in {13, 29, 41, 43}
    roots_ok = True
    roots_map = {}
    for p in (13, 29, 41, 43):
        rs = [x for x in range(p) if (x * x * x - x * x - 2 * x + 1) % p == 0]
        roots_map[str(p)] = rs
        rep_rs = res["part_a_splitting_primes"][str(p)]["r_roots_x3_mx2_m2x_p1"]
        if len(rs) != 3 or sorted(rs) != sorted(rep_rs):
            roots_ok = False

    # 2. Check rank_{F_13}(I_7 + 3 A(Cbar_7)) == 4
    mat_cb7 = [[((1 if i == j else 0) + 3 * cb7[i][j]) % 13 for j in range(7)] for i in range(7)]
    rk_cb7_13 = _rank_mod_p(mat_cb7, 13)

    # 3. Check rank_{F_13}(I_7 + r_j^{-1} A(C_7)) == 5 for all 3 roots mod 13
    rks_c7_13 = []
    for r in roots_map["13"]:
        rinv = pow(r, 11, 13)
        mat = [[((1 if i == j else 0) + rinv * c7[i][j]) % 13 for j in range(7)] for i in range(7)]
        rks_c7_13.append(_rank_mod_p(mat, 13))

    # 4. Check M_13 kron M_13 fits Cbar_7^{*2} with exact rank 9 over F_13
    src = res["part_b_products"]["Cbar7_or2_kron_Mp"]["13"]["source"]
    if src == "clique_cover_witness":
        m13 = [[0] * 7 for _ in range(7)]
        for cl in ((0, 2, 4), (1, 3, 5), (6,)):
            for i in cl:
                for j in cl:
                    m13[i][j] = 1
    else:
        assert src.startswith("sym_circulant_")
        row = json.loads(src.replace("sym_circulant_", ""))
        m13 = [[row[(j - i) % 7] % 13 for j in range(7)] for i in range(7)]
    k49 = [[(m13[u // 7][v // 7] * m13[u % 7][v % 7]) % 13 for v in range(49)] for u in range(49)]
    viols = sum(
        1 for u in range(49) for v in range(49)
        if (u == v and k49[u][v] != 1) or (c7_sq[u][v] == 1 and k49[u][v] != 0)
    )
    rk_k49 = _rank_mod_p(k49, 13)

    # 5. Bukh-Cox sanity
    vt7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    bc_ok = (13 > vt7 * vt7) and (res["part_c_bukh_cox_and_verdict"]["bukh_cox_minrk_C7_sq_floor"] == 13)

    ok = roots_ok and (rk_cb7_13 == 4) and all(r == 5 for r in rks_c7_13) and (viols == 0) and (rk_k49 == 9) and bc_ok
    return {
        "pass": ok,
        "roots_by_p": roots_map,
        "roots_ok": roots_ok,
        "rank_F13_I_plus_3_Cbar7": rk_cb7_13,
        "ranks_F13_I_plus_rinv_C7": rks_c7_13,
        "M13_source": src,
        "M13_kron_violations": viols,
        "M13_kron_rank_F13": rk_k49,
        "bukh_cox_ok": bc_ok,
    }


def main() -> None:
    t0 = time.perf_counter()
    hyg = check_hygiene()
    vo = check_verify_only()
    alpha = check_alpha_independent()
    beta = check_beta_independent()
    dt = round(time.perf_counter() - t0, 3)

    failed = [k for k, v in (("hygiene", hyg), ("verify_only", vo), ("alpha_fftn", alpha), ("beta_fp", beta)) if not v["pass"]]
    overall = "PASS" if not failed else "FAIL"
    report = {
        "overall": overall,
        "failed": failed,
        "runtime_seconds": dt,
        "hygiene": hyg,
        "verify_only": vo,
        "alpha_independent_fftn": alpha,
        "beta_independent_fp": beta,
    }
    write_strict_json(REPORT_JSON, report)
    jsha = sha256_file(REPORT_JSON)
    md = [
        "# Chunk 21 — Independent `Gamma-Verifier` Audit",
        "",
        f"- **Verdict:** `{overall}` (`failed={failed}`)",
        f"- **Runtime:** `{dt:.3f} s` (single-threaded, zero shared code)",
        f"- **`gamma_chunk21_report.json` SHA-256:** `{jsha}`",
        "",
        f"- **Hygiene:** `pass={hyg['pass']}` (`py={hyg['py_count']}`, `json={hyg['json_count']}`, `stray={hyg['stray']}`, `violations={hyg['protected_violations']}`)",
        f"- **Verify-only SHA invariance:** `pass={vo['pass']}`",
        f"- **Alpha independent `np.fft.fftn`:** `pass={alpha['pass']}` (`max_abs_diff={alpha['max_abs_diff_fftn']:.3e}`)",
        f"- **Beta independent `F_p` audit:** `pass={beta['pass']}` (`I+3A(Cbar_7) rk={beta['rank_F13_I_plus_3_Cbar7']}`, `I+r_j^-1 A(C_7) rks={beta['ranks_F13_I_plus_rinv_C7']}`, `M_13 kron rk={beta['M13_kron_rank_F13']}`)",
    ]
    REPORT_MD.write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"OVERALL: {overall} | failed={failed} | runtime={dt:.3f}s | sha256={jsha}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
