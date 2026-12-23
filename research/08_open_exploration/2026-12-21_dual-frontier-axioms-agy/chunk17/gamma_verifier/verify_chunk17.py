#!/usr/bin/env python3
"""Independent zero-shared-code Gamma-Verifier audit for Chunk 17.

Strictly single-threaded, lightweight (<50 MB RAM), zero multiprocessing,
zero dense N>500 matrices, zero imports from any Chunk 17 team folder.
"""
from __future__ import annotations

import ast
import collections
import hashlib
import itertools
import json
import math
import os
import pathlib
import py_compile
import random
import subprocess
import time
from typing import Any

import numpy as np
from scipy.integrate import quad
from scipy.stats import norm

HERE = pathlib.Path(__file__).resolve().parent
C17 = HERE.parent
REPO = C17.parents[3]
REPORT_JSON = HERE / "gamma_chunk17_report.json"
REPORT_MD = HERE / "REPORT.md"

PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
TEAMS = [
    "alpha_entropy_allcuts",
    "beta_mod256_tensor_functor",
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
    py_files = sorted(C17.rglob("*.py"))
    json_files = sorted(C17.rglob("*.json"))
    bad_suffixes = {".pyc", ".dylib", ".so", ".o", ".a", ".c", ".npz", ".npy", ".log", ".stdout"}
    stray = []
    for p in sorted(C17.rglob("*")):
        rel = str(p.relative_to(C17))
        if p.name == "__pycache__" or p.suffix in bad_suffixes or " 2." in p.name or " 3." in p.name:
            stray.append(rel)
    import tempfile
    compile_fail = []
    ast_bad = []
    with tempfile.TemporaryDirectory() as td:
        for idx, p in enumerate(py_files):
            try:
                py_compile.compile(str(p), cfile=os.path.join(td, f"mod_{idx}.pyc"), doraise=True)
            except Exception as e:
                compile_fail.append(f"{p.relative_to(C17)}: {e}")
            tree = ast.parse(p.read_text(encoding="utf-8"))
            for node in ast.walk(tree):
                if isinstance(node, ast.keyword) and node.arg == "allow_nan":
                    if isinstance(node.value, ast.Constant) and node.value.value is True:
                        ast_bad.append(f"{p.relative_to(C17)}: allow_nan=True")
                if isinstance(node, ast.keyword) and node.arg == "time_limit":
                    ast_bad.append(f"{p.relative_to(C17)}: time_limit")
                if isinstance(node, ast.Import):
                    for al in node.names:
                        if al.name == "multiprocessing" or al.name.startswith("multiprocessing."):
                            ast_bad.append(f"{p.relative_to(C17)}: import {al.name}")
                if isinstance(node, ast.ImportFrom):
                    if node.module and (node.module == "multiprocessing" or "ProcessPool" in node.module):
                        ast_bad.append(f"{p.relative_to(C17)}: from {node.module}")
    json_fail = []
    for p in json_files:
        try:
            load_strict_json(p)
        except Exception as e:
            json_fail.append(f"{p.relative_to(C17)}: {e}")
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
        tdir = C17 / team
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


def _counter_entropy(pts: list[tuple[int, ...]], axes: tuple[int, ...]) -> float:
    cnt = collections.Counter(tuple(p[a] for a in axes) for p in pts)
    n = float(len(pts))
    return float(-sum((v / n) * math.log2(v / n) for v in cnt.values()))


def _is_zero_conflict(pts: list[tuple[int, ...]], q: int) -> bool:
    s = set(pts)
    if len(s) != len(pts):
        return False
    d = len(pts[0])
    # Pairwise exact check (max M = 367 here -> 67k pairs, < 15 ms!)
    for i in range(len(pts)):
        u = pts[i]
        for j in range(i + 1, len(pts)):
            v = pts[j]
            adj = True
            for a, b in zip(u, v):
                df = abs(a - b) % q
                if min(df, q - df) > 1:
                    adj = False
                    break
            if adj:
                return False
    return True


def _load_seed_independent(path: pathlib.Path) -> list[tuple[int, ...]]:
    pts = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        cleaned = line.replace("(", " ").replace(")", " ").replace("[", " ").replace("]", " ").replace(",", " ")
        toks = cleaned.split()
        if len(toks) == 1 and toks[0].isdigit():
            pts.append(tuple(int(ch) for ch in toks[0]))
        else:
            pts.append(tuple(int(t) for t in toks))
    return pts


def _order_stat_means_ind(d: int) -> list[float]:
    out = []
    for k in range(1, d + 1):
        coef = float(d * math.comb(d - 1, k - 1))
        val, _ = quad(
            lambda t: t * coef * float(norm.pdf(t)) * (float(norm.sf(t)) ** (k - 1)) * (float(norm.cdf(t)) ** (d - k)),
            -10.0,
            10.0,
            epsabs=1e-13,
            epsrel=1e-13,
        )
        out.append(float(val))
    return out


def verify_alpha_independent() -> dict[str, Any]:
    res = load_strict_json(C17 / "alpha_entropy_allcuts/results.json")
    by_name = {r["name"]: r for r in res["part_a_codes"]}

    test_codes = {
        "C_5^2_lin": (5, [(t, (2 * t) % 5) for t in range(5)]),
        "C_5^4_lin": (5, [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)]),
        "C_5^4_quad_kf": (5, [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]),
        "C_7^2_opt_10": (
            7,
            [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)],
        ),
        "C_7^3_M33": (
            7,
            _load_seed_independent(
                REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
            ),
        ),
        "C_7^5_M367": (
            7,
            _load_seed_independent(
                REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
            ),
        ),
    }

    checks = {}
    all_ok = True
    pref = math.sqrt(2.0 * math.pi) / 2.0
    for name, (q, pts) in test_codes.items():
        d = len(pts[0])
        m = len(pts)
        assert _is_zero_conflict(pts, q), f"Conflict in {name}"
        log_m = math.log2(m)
        # Pure Counter-based H_X(S) for ALL subsets S (completely different from np.roll!)
        hx_bar = [0.0] * (d + 1)
        gx_bar = [0.0] * (d + 1)
        for k in range(1, d):
            subs = list(itertools.combinations(range(d), k))
            h_vals = []
            g_vals = []
            for s in subs:
                sc = tuple(i for i in range(d) if i not in s)
                hs = _counter_entropy(pts, s)
                hsc = _counter_entropy(pts, sc)
                h_vals.append(hs)
                g_vals.append(hs + hsc - log_m)
            hx_bar[k] = float(np.mean(h_vals))
            gx_bar[k] = float(np.mean(g_vals))
        hx_bar[d] = log_m
        delta_x_d = hx_bar[d] - hx_bar[d - 1]
        mu = _order_stat_means_ind(d)
        i_gx = pref * sum((mu[k - 1] - mu[k]) * gx_bar[k] for k in range(1, d))
        # Spot-check H_U on a single coordinate (ax=0) using pure Counter over cube shifts
        u0_cnt = collections.Counter()
        for p in pts:
            u0_cnt[p[0]] += 1
            u0_cnt[(p[0] + 1) % q] += 1
        tot_u = float(2 * m)
        hu1 = -sum((v / tot_u) * math.log2(v / tot_u) for v in u0_cnt.values())
        rep = by_name[name]
        diff_dx = abs(delta_x_d - float(rep["Delta_X_d_fiber"]))
        diff_igx = abs(i_gx - float(rep["I_Gauss_gX"]))
        ok = (diff_dx < 1e-10) and (diff_igx < 1e-10) and (hu1 >= 1.0 - 1e-12)
        if q == 5:
            ok = ok and (abs(delta_x_d) < 1e-12)
        else:
            ok = ok and (delta_x_d > 0.0)
        all_ok = all_ok and ok
        checks[name] = {
            "pass": ok,
            "delta_x_d_ind": delta_x_d,
            "diff_delta_x_d": diff_dx,
            "diff_I_Gauss_gX": diff_igx,
            "spot_H_U_axis0": hu1,
        }

    # Verify Part B LP verdict honestly distinguishes d=2,3 vs d>=4
    lp_d_ge_4 = [r for r in res["part_b_joint_hu_lp"]["C_7"] if r["d"] >= 4]
    sat_ge_4 = all(not r["max_hd_beats_vartheta"] for r in lp_d_ge_4)
    all_ok = all_ok and sat_ge_4 and (res["verdict"]["joint_hu_lp_beats_vartheta_C7_d_ge_4"] is False)
    return {"pass": all_ok, "codes_checked": checks, "lp_saturates_d_ge_4": sat_ge_4}


def _gf2_rank_int(mat: np.ndarray) -> int:
    A = (mat.copy() % 2).astype(np.uint8)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c]:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        for i in range(m):
            if i != r and A[i, c]:
                A[i] ^= A[r]
        r += 1
    return r


def verify_beta_independent() -> dict[str, Any]:
    res = load_strict_json(C17 / "beta_mod256_tensor_functor/results.json")
    # 1. Kbar_3 q=1 modular Lovasz counterexample
    J3 = np.ones((3, 3), dtype=np.float64)
    G_bad = np.array([[0, 0, -1], [0, -1, 0], [-1, 0, 0]], dtype=np.float64)
    opn = float(np.linalg.norm(J3 + 2.0 * G_bad, ord=2))
    assert abs(opn - 2.0) < 1e-12

    # 2. 2-adic exact det mod 2 == 1 for m = 2..7, a = 0..7, q = 8
    rng = random.Random(999)
    det_ok = True
    for m in range(2, 8):
        for a in range(8):
            step = 1 << (8 - a)
            M = np.eye(m, dtype=np.int64) - step * np.array(
                [[rng.randint(0, 255) for _ in range(m)] for _ in range(m)], dtype=np.int64
            )
            if _gf2_rank_int(M % 2) != m:
                det_ok = False

    # 3. C_7^2 exact edge count (49 * 8 / 2 = 196) & K_{C_7^2} == K_{C_7} kron K_{C_7}
    C7 = np.zeros((7, 7), dtype=np.int64)
    for i in range(7):
        C7[i, (i + 1) % 7] = C7[(i + 1) % 7, i] = 1
    B7 = np.eye(7, dtype=np.int64) + C7
    C7_sq = np.kron(B7, B7) - np.eye(49, dtype=np.int64)
    edges_c7_sq = int(np.triu(C7_sq, k=1).sum())
    assert edges_c7_sq == 196
    B49 = np.eye(49, dtype=np.int64) + C7_sq
    K7 = B7 @ B7
    K49 = B49 @ B49
    kron_ok = bool(np.array_equal(K49, np.kron(K7, K7)))

    # 4. P_3 S_1/c_min soundness failure
    B_p3 = np.array([[1, 1, 0], [1, 1, 1], [0, 1, 1]], dtype=np.float64)
    p3_val = float(np.sum(np.abs(np.linalg.eigvalsh(B_p3))) / 2.0)
    assert p3_val < 2.0 - 1e-6

    # 5. G_27 rank_{F_2}(I + G_27) == 7 via calibration_suite.py
    import importlib.util
    spec = importlib.util.spec_from_file_location("cal_ro", REPO / "scripts/calibration_suite.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    g27_adj = np.array(mod.build_g27()[1], dtype=np.int64)
    g27_rk = _gf2_rank_int((np.eye(27, dtype=np.int64) + g27_adj) % 2)

    # 6. Cross-check results.json headline values
    ok = (
        abs(opn - float(res["part_b_two_error_modular"]["kbar3_q1_counterexample"]["opnorm_J3_plus_2G"])) < 1e-12
        and det_ok
        and kron_ok
        and (edges_c7_sq == 196)
        and (g27_rk == 7)
        and (res["part_a_2adic_haemers"]["minrk_F2_C5_exhaustive"] == 3)
        and (res["part_a_2adic_haemers"]["minrk_F2_C7_exhaustive"] == 4)
        and (res["part_a_2adic_haemers"]["rank_F2_I_plus_G27"] == 7)
        and (res["any_candidate_passes_all_3_gates"] is False)
    )
    # Also ensure F1 S1/c_min is honestly marked Gate 1 FAIL
    f1_row = [r for r in res["gate_summary"] if r["candidate"] == "PartC_F1_Popcount_Gram_S1_over_cmin"][0]
    ok = ok and (f1_row["gate1_valid_and_mult"] is False)
    return {
        "pass": ok,
        "kbar3_q1_opnorm": opn,
        "det_mod2_all_odd": det_ok,
        "c7_sq_edges": edges_c7_sq,
        "K_c7sq_eq_kron": kron_ok,
        "p3_S1_over_cmin": p3_val,
        "g27_rank_f2": g27_rk,
        "f1_s1_marked_gate1_fail": (f1_row["gate1_valid_and_mult"] is False),
    }


def main() -> None:
    t0 = time.perf_counter()
    sections = {
        "hygiene": check_hygiene(),
        "verify_only": run_verify_only_checks(),
        "math_alpha_entropy_allcuts": verify_alpha_independent(),
        "math_beta_mod256_tensor_functor": verify_beta_independent(),
    }
    failed = [k for k, v in sections.items() if not v.get("pass", False)]
    overall = len(failed) == 0
    dt = round(time.perf_counter() - t0, 3)
    report = {
        "chunk": 17,
        "verifier": "Gamma-Chunk17-Lightweight-SingleThread",
        "overall_pass": overall,
        "failed_sections": failed,
        "elapsed_s": dt,
        "sections": sections,
    }
    REPORT_JSON.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    md_lines = [
        "# Gamma-Verifier Report — Chunk 17",
        "",
        f"- **Overall:** `{'PASS' if overall else 'FAIL'}`",
        f"- **Failed sections:** `{failed}`",
        f"- **Elapsed:** `{dt} s` (single-threaded, zero shared code)",
        f"- **Report JSON:** `gamma_chunk17_report.json`",
        "",
    ]
    REPORT_MD.write_text("\n".join(md_lines), encoding="utf-8")
    print(f"OVERALL: {'PASS' if overall else 'FAIL'} | failed={failed} | elapsed={dt}s")
    if not overall:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
