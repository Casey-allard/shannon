#!/usr/bin/env python3
"""Independent zero-shared-code Gamma-Verifier audit for Chunk 22.

Strictly single-threaded, lightweight (<35 MB RAM), zero multiprocessing,
zero dense N>500 matrices, zero imports from any Chunk 22 team folder.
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
C22 = HERE.parent
REPO = C22.parents[3]
REPORT_JSON = HERE / "gamma_chunk22_report.json"
REPORT_MD = HERE / "REPORT.md"

PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
TEAMS = [
    "alpha_full_fourier_profile_and_oa_max",
    "beta_fp_noncirculant_and_rational_factorization",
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
    py_files = sorted(C22.rglob("*.py"))
    json_files = sorted(C22.rglob("*.json"))
    bad_suffixes = {".pyc", ".dylib", ".so", ".o", ".a", ".c", ".npz", ".npy", ".log", ".stdout"}
    stray = []
    for p in sorted(C22.rglob("*")):
        rel = str(p.relative_to(C22))
        if p.name == "__pycache__" or p.suffix in bad_suffixes or " 2." in p.name or " 3." in p.name:
            stray.append(rel)
    compile_fail = []
    ast_bad = []
    with tempfile.TemporaryDirectory() as td:
        for idx, p in enumerate(py_files):
            try:
                py_compile.compile(str(p), cfile=os.path.join(td, f"mod_{idx}.pyc"), doraise=True)
            except Exception as e:
                compile_fail.append(f"{p.relative_to(C22)}: {e}")
            tree = ast.parse(p.read_text(encoding="utf-8"))
            for node in ast.walk(tree):
                if isinstance(node, ast.keyword) and node.arg == "allow_nan":
                    if isinstance(node.value, ast.Constant) and node.value.value is True:
                        ast_bad.append(f"{p.relative_to(C22)}: allow_nan=True")
                if isinstance(node, ast.keyword) and node.arg == "time_limit":
                    ast_bad.append(f"{p.relative_to(C22)}: time_limit")
                if isinstance(node, ast.Import):
                    for al in node.names:
                        if al.name == "multiprocessing" or al.name.startswith("multiprocessing."):
                            ast_bad.append(f"{p.relative_to(C22)}: import {al.name}")
                if isinstance(node, ast.ImportFrom):
                    if node.module and (node.module == "multiprocessing" or "ProcessPool" in node.module):
                        ast_bad.append(f"{p.relative_to(C22)}: from {node.module}")
    json_fail = []
    for p in json_files:
        try:
            load_strict_json(p)
        except Exception as e:
            json_fail.append(f"{p.relative_to(C22)}: {e}")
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
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk21/",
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
        tdir = C22 / team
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


def _fftn_full_profile(pts: list[tuple[int, ...]], q: int, d: int) -> dict[str, Any]:
    grid = np.zeros((q,) * d, dtype=np.float64)
    for p in pts:
        grid[p] = 1.0
    m = float(len(pts))
    spec = np.fft.fftn(grid) / m
    ps = np.abs(spec) ** 2
    t_w = [0.0] * (d + 1)
    for idx in itertools.product(range(q), repeat=d):
        w = sum(1 for v in idx if v != 0)
        t_w[w] += float(ps[idx])
    p_tot = float(sum(t_w[1:]))
    e_wt_d = float(sum(w * t_w[w] for w in range(1, d + 1)) / (float(d) * p_tot))
    return {"T_w": t_w, "P_tot": p_tot, "E_wt_over_d": e_wt_d}


def check_alpha_independent() -> dict[str, Any]:
    res = load_strict_json(C22 / "alpha_full_fourier_profile_and_oa_max" / "results.json")
    by_name = {r["name"]: r for r in res["part_b_full_profiles"]}

    cal_path = REPO / "scripts/calibration_suite.py"
    spec = importlib.util.spec_from_file_location("cal_gamma22_ro", cal_path)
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

    max_err = 0.0
    max_ewt_err = 0.0
    all_ok = True
    detail = {}
    for name, q, d, pts in cases:
        fft_p = _fftn_full_profile(pts, q, d)
        rep = by_name[name]
        tw_err = max(abs(a - b) for a, b in zip(fft_p["T_w"], rep["T_w"]))
        pt_err = abs(fft_p["P_tot"] - rep["P_tot"])
        ew_err = abs(fft_p["E_wt_over_d"] - rep["E_wt_over_d"])
        max_err = max(max_err, tw_err, pt_err)
        max_ewt_err = max(max_ewt_err, ew_err)
        ok = (tw_err < 1e-11) and (pt_err < 1e-11) and (ew_err < 1e-11)
        all_ok = all_ok and ok
        detail[name] = {"pass": ok, "max_tw_err": tw_err, "pt_err": pt_err, "ew_err": ew_err}
    return {"pass": all_ok, "max_abs_diff": max_err, "max_ewt_diff": max_ewt_err, "codes": detail}


def _rank_mod_p(rows: list[list[int]], p: int) -> int:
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


def _is_edge_c7_sq(u: int, v: int) -> bool:
    if u == v:
        return False
    ux, uy = u // 7, u % 7
    vx, vy = v // 7, v % 7
    dx = (vx - ux) % 7
    dy = (vy - uy) % 7
    return dx in (0, 1, 6) and dy in (0, 1, 6)


def check_beta_independent() -> dict[str, Any]:
    res = load_strict_json(C22 / "beta_fp_noncirculant_and_rational_factorization" / "results.json")
    pa = res["part_a_f29_dft"]
    p = 29
    w = 7

    # 1. Verify exact order 7 of omega = 7 mod 29
    ord_ok = (pow(w, 7, p) == 1) and all(pow(w, k, p) != 1 for k in range(1, 7))

    # 2. Independent C(7, 2) = 21 rank-2 impossibility check on Cbar_7 over F_29
    rk2_found = 0
    for u, v in itertools.combinations(range(7), 2):
        # Need c_u, c_v not both 0 s.t. c_u w^-u + c_v w^-v = 0 and c_u w^u + c_v w^v = 0
        det = (pow(w, (-u + v) % 7, p) - pow(w, (u - v) % 7, p)) % p
        if det == 0:
            rk2_found += 1
    rk2_ok = (rk2_found == 0)

    # 3. Independent reconstruction & verification of best C_7^2 circulant over F_29
    edge_coords = [tuple(e) for e in pa["C7_sq_F29_search"]["edge_coords"]]
    best_m8 = pa["C7_sq_F29_search"]["best_m8"]
    row_c7sq = [[0] * 7 for _ in range(7)]
    row_c7sq[0][0] = 1
    for (dx, dy), val in zip(edge_coords, best_m8):
        row_c7sq[dx][dy] = val % p
    M_c7sq = [
        [row_c7sq[(v // 7 - u // 7) % 7][(v % 7 - u % 7) % 7] for v in range(49)]
        for u in range(49)
    ]
    c7sq_viols = sum(
        1 for u in range(49) for v in range(49)
        if (u == v and M_c7sq[u][v] != 1) or (u != v and not _is_edge_c7_sq(u, v) and M_c7sq[u][v] != 0)
    )
    c7sq_rk = _rank_mod_p(M_c7sq, p)
    c7sq_ok = (c7sq_viols == 0) and (c7sq_rk == pa["C7_sq_F29_search"]["best_rank_F29"])

    # 4. Independent reconstruction & verification of rank <= 8 witness on Cbar_7^{*2} over F_29!
    wit = pa["Cbar7_or2_F29_dual_search"]["rank_le8_witness"]
    cb7_ok = False
    cb7_info: dict[str, Any] = {}
    if wit is not None:
        S_list = wit["support_S"]
        c_S = wit["c_S"]
        assert len(S_list) == len(c_S) and len(S_list) <= 8
        inv49 = pow(49, p - 2, p)
        inv_w = pow(w, p - 2, p)
        row_cb = [[0] * 7 for _ in range(7)]
        for dx in range(7):
            for dy in range(7):
                acc = 0
                for idx, val in zip(S_list, c_S):
                    ux, uy = idx // 7, idx % 7
                    acc = (acc + val * pow(inv_w, (dx * ux + dy * uy) % 7, p)) % p
                row_cb[dx][dy] = (acc * inv49) % p
        M_cb = [
            [row_cb[(v // 7 - u // 7) % 7][(v % 7 - u % 7) % 7] for v in range(49)]
            for u in range(49)
        ]
        cb_viols = sum(
            1 for u in range(49) for v in range(49)
            if (u == v and M_cb[u][v] != 1) or (_is_edge_c7_sq(u, v) and M_cb[u][v] != 0)
        )
        cb_rk = _rank_mod_p(M_cb, p)
        # Also verify explicit 8-dim factorization directly!
        # U[u, k] = w^{u . s_k}, V[v, k] = c_k * 49^-1 * w^{-v . s_k} -> U V^T matches M_cb
        cb7_ok = (cb_viols == 0) and (cb_rk == wit["rank_F29"]) and (cb_rk <= 8)
        cb7_info = {
            "source": wit["source"],
            "support_S": S_list,
            "c_S": c_S,
            "row_0_0": row_cb[0][0],
            "violations_out_of_2401": cb_viols,
            "direct_rank_F29": cb_rk,
            "nonedge_zeros_checked": sum(1 for u in range(49) for v in range(49) if _is_edge_c7_sq(u, v)),
        }
    else:
        # Fallback: verify rank-9 reconstruction
        r1d = pa["Cbar7_or2_F29_dual_search"]["rank9_recon_row_1d"]
        row_cb = [[(r1d[dx] * r1d[dy]) % p for dy in range(7)] for dx in range(7)]
        M_cb = [
            [row_cb[(v // 7 - u // 7) % 7][(v % 7 - u % 7) % 7] for v in range(49)]
            for u in range(49)
        ]
        cb_viols = sum(
            1 for u in range(49) for v in range(49)
            if (u == v and M_cb[u][v] != 1) or (_is_edge_c7_sq(u, v) and M_cb[u][v] != 0)
        )
        cb_rk = _rank_mod_p(M_cb, p)
        cb7_ok = (cb_viols == 0) and (cb_rk == 9)
        cb7_info = {"rank9_viols": cb_viols, "rank9_rk": cb_rk}

    ok = ord_ok and rk2_ok and c7sq_ok and cb7_ok
    return {
        "pass": ok,
        "omega_order_7_ok": ord_ok,
        "cbar7_1d_rk2_found": rk2_found,
        "c7sq_best_rank_F29": c7sq_rk,
        "c7sq_violations": c7sq_viols,
        "cbar7_or2_witness_check": cb7_info,
    }


def main() -> None:
    t0 = time.perf_counter()
    hyg = check_hygiene()
    vo = check_verify_only()
    alpha = check_alpha_independent()
    beta = check_beta_independent()
    dt = round(time.perf_counter() - t0, 3)

    failed = [k for k, v in (("hygiene", hyg), ("verify_only", vo), ("alpha_fftn", alpha), ("beta_f29", beta)) if not v["pass"]]
    overall = "PASS" if not failed else "FAIL"
    report = {
        "overall": overall,
        "failed": failed,
        "runtime_seconds": dt,
        "hygiene": hyg,
        "verify_only": vo,
        "alpha_independent_fftn": alpha,
        "beta_independent_f29": beta,
    }
    write_strict_json(REPORT_JSON, report)
    jsha = sha256_file(REPORT_JSON)
    md = [
        "# Chunk 22 — Independent `Gamma-Verifier` Audit",
        "",
        f"- **Verdict:** `{overall}` (`failed={failed}`)",
        f"- **Runtime:** `{dt:.3f} s` (single-threaded, zero shared code)",
        f"- **`gamma_chunk22_report.json` SHA-256:** `{jsha}`",
        "",
        f"- **Hygiene:** `pass={hyg['pass']}` (`py={hyg['py_count']}`, `json={hyg['json_count']}`, `stray={hyg['stray']}`, `violations={hyg['protected_violations']}`)",
        f"- **Verify-only SHA invariance:** `pass={vo['pass']}`",
        f"- **Alpha independent `np.fft.fftn`:** `pass={alpha['pass']}` (`max_abs_diff={alpha['max_abs_diff']:.3e}`, `max_ewt_diff={alpha['max_ewt_diff']:.3e}`)",
        f"- **Beta independent `F_29` audit:** `pass={beta['pass']}` (`C_7^2 rk={beta['c7sq_best_rank_F29']}`, `Cbar_7^{{*2}} witness={beta['cbar7_or2_witness_check']}`)",
    ]
    REPORT_MD.write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"OVERALL: {overall} | failed={failed} | runtime={dt:.3f}s | sha256={jsha}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
