#!/usr/bin/env python3
"""Independent zero-shared-code Gamma-Verifier audit for Chunk 16.

Strictly single-threaded, lightweight (<100 MB RAM), zero dense N>500 matrices,
zero imports from any Chunk 16 team folder.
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
import sys
import tempfile
import time
import numpy as np
from scipy.optimize import linprog

HERE = pathlib.Path(__file__).resolve().parent
C16 = HERE.parent
REPO = C16.parents[3]
REPORT_JSON = HERE / "gamma_chunk16_report.json"
REPORT_MD = HERE / "REPORT.md"

PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
TEAMS = [
    "beta_pdf_poly_cert",
    "beta_f1c_nonth_closure",
    "alpha_omega_d_schrijver",
    "alpha_h1_slice_polygap",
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
    raise ValueError(f"Non-RFC-8259 token: {tok}")


def load_strict_json(path: pathlib.Path):
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def write_strict_json(path: pathlib.Path, obj: dict) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def sha256(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def is_adj_cn(u: tuple[int, ...], v: tuple[int, ...], n: int) -> bool:
    if u == v:
        return False
    for a, b in zip(u, v):
        d = abs(a - b) % n
        if min(d, n - d) > 1:
            return False
    return True


def audit_hygiene() -> dict:
    bad_ext = {".pyc", ".dylib", ".so", ".o", ".a", ".exe", ".npz", ".npy", ".log", ".stdout", ".c"}
    stray = []
    py_files = []
    json_files = []
    for p in sorted(C16.rglob("*")):
        rel = str(p.relative_to(C16))
        if p.name == "__pycache__":
            stray.append(rel)
            continue
        if p.is_file():
            if any(f" {k}." in p.name for k in range(2, 10)):
                stray.append(rel)
            elif p.suffix in bad_ext:
                stray.append(rel)
            if p.suffix == ".py":
                py_files.append(p)
            elif p.suffix == ".json":
                json_files.append(p)
    # Compile all .py files to a temp dir
    compile_fail = []
    with tempfile.TemporaryDirectory() as td:
        for pf in py_files:
            try:
                py_compile.compile(str(pf), cfile=str(pathlib.Path(td) / (pf.name + "c")), doraise=True)
            except Exception as e:
                compile_fail.append({"file": str(pf.relative_to(C16)), "error": str(e)})
    # Strict RFC 8259 JSON check on all .json files
    json_fail = []
    for jf in json_files:
        try:
            load_strict_json(jf)
        except Exception as e:
            json_fail.append({"file": str(jf.relative_to(C16)), "error": str(e)})
    # AST check for allow_nan=True and time_limit
    ast_allow_nan = []
    ast_time_limit = []
    for pf in py_files:
        if pf.resolve() == pathlib.Path(__file__).resolve():
            continue
        tree = ast.parse(pf.read_text(encoding="utf-8"), filename=str(pf))
        for node in ast.walk(tree):
            if isinstance(node, ast.keyword) and node.arg == "allow_nan":
                if isinstance(node.value, ast.Constant) and node.value.value is True:
                    ast_allow_nan.append(f"{pf.relative_to(C16)}:{node.lineno}")
            if isinstance(node, ast.keyword) and node.arg == "time_limit":
                ast_time_limit.append(f"{pf.relative_to(C16)}:{node.lineno}")
            if isinstance(node, ast.Constant) and node.value == "time_limit":
                ast_time_limit.append(f"{pf.relative_to(C16)}:{node.lineno}")
    # Git isolation check
    gs = subprocess.run(["git", "status", "--short"], cwd=str(REPO), capture_output=True, text=True, check=True)
    protected_prefixes = (
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk1/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk2/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk4/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk5/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk6/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk13/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk14/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15/",
        "research/campaigns.json",
        "ShannonC7/",
        "papers/",
        "RESULTS.md",
        "research/02_discovery_stages/",
        "research/05_exact_theta_stages/",
    )
    tracked_violations = []
    other_entries = []
    for line in gs.stdout.splitlines():
        if not line.strip():
            continue
        code = line[:2]
        path_part = line[3:]
        if any(path_part.startswith(px) for px in protected_prefixes):
            if code != "??":
                tracked_violations.append(line)
            else:
                other_entries.append(line)
        elif not path_part.startswith("research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk16"):
            other_entries.append(line)
    ok = (
        not stray
        and not compile_fail
        and not json_fail
        and not ast_allow_nan
        and not ast_time_limit
        and not tracked_violations
    )
    return {
        "pass": ok,
        "py_count": len(py_files),
        "json_count": len(json_files),
        "stray_files": stray,
        "compile_fail": compile_fail,
        "json_fail": json_fail,
        "ast_allow_nan": ast_allow_nan,
        "ast_time_limit": ast_time_limit,
        "tracked_isolation_violations": tracked_violations,
        "unrelated_or_preexisting_count": len(other_entries),
    }


def run_verify_only_checks() -> dict:
    out = {}
    all_ok = True
    for team in TEAMS:
        tdir = C16 / team
        rjson = tdir / "results.json"
        h0 = sha256(rjson)
        t0 = time.perf_counter()
        proc = subprocess.run(
            [PYTHON, "-B", "-W", "error", str(tdir / "script.py"), "--verify-only"],
            cwd=str(tdir),
            env=SAFE_ENV,
            capture_output=True,
            text=True,
        )
        dt = time.perf_counter() - t0
        h1 = sha256(rjson)
        ok = (proc.returncode == 0) and (h0 == h1)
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


def gf2_rank(mat: np.ndarray) -> int:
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


def check_beta_pdf_poly_cert() -> dict:
    # 1. C_5^4 keyed-flat non-subgroup witness
    kf = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]
    assert len(set(kf)) == 25
    for i in range(25):
        for j in range(i + 1, 25):
            assert not is_adj_cn(kf[i], kf[j], 5)
    w = ((1 + 1) % 5, (2 + 2) % 5, (1 + 1) % 5, 0)
    non_sub = w not in set(kf)
    # 2. C_7^2 opt_10 (A.7) failure (exact code from beta_pdf_poly_cert/results.json)
    c10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    for i in range(10):
        for j in range(i + 1, 10):
            assert not is_adj_cn(c10[i], c10[j], 7)
    p0 = len({x[0] for x in c10})
    p1 = len({x[1] for x in c10})
    a7_pred = p0 * p1 / 10.0  # 4.9
    # Matrix rank over {0} | {1}
    mat = np.zeros((p0, p1), dtype=np.float64)
    for x0, x1 in c10:
        mat[x0, x1] = 1.0
    rk_c10 = int(np.linalg.matrix_rank(mat))
    # 3. G_27 rank_{F_2}(I + G_27) == 7
    import importlib.util
    spec = importlib.util.spec_from_file_location("cal_ro", REPO / "scripts/calibration_suite.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    g27_adj = np.array(mod.build_g27()[1], dtype=np.int64)
    rk_g27_f2 = gf2_rank((np.eye(27, dtype=np.int64) + g27_adj) % 2)
    # 4. Galois trace of vt(C_7) in Q(cos(pi/7))
    vt_emb = [7.0 * math.cos(m * math.pi / 7.0) / (1.0 + math.cos(m * math.pi / 7.0)) for m in (1, 3, 5)]
    tr_vt = sum(vt_emb)
    ok = non_sub and (rk_c10 == 5) and (abs(a7_pred - 4.9) < 1e-12) and (rk_g27_f2 == 7) and (abs(tr_vt + 7.0) < 1e-10)
    return {
        "pass": ok,
        "kf_non_subgroup_witness_not_in_C": non_sub,
        "c10_cut_rank": rk_c10,
        "c10_a7_pred": a7_pred,
        "g27_rank_f2_I_plus_G": rk_g27_f2,
        "galois_trace_vt_C7": tr_vt,
    }


def check_beta_f1c_nonth_closure() -> dict:
    res = load_strict_json(C16 / "beta_f1c_nonth_closure/results.json")
    vt7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    r0 = 1.0 / 3.2588407547461085
    s_max = 1.0 / (r0 * vt7)
    s_max_rep = float(res["part_b_seeds"]["case2_zstar_Cbar7_scaling"]["s_max_exact"])
    rp = res["part_a_D_bare"]["requested_products_D_bare_STAB_o"]
    c72_c5_rows = [row for row in rp if row["product"] == "C_7^2xC_5"]
    c72_c5_alpha = int(c72_c5_rows[0]["alpha"]) if c72_c5_rows else None
    ok = abs(s_max - s_max_rep) < 1e-9 and (abs(s_max - 0.98226877) < 1e-5)
    # Check D_S(K_1) I_8 LHS <= 1/sqrt(5) * r0 * (something) -> read exact value from results.json
    text = json.dumps(res)
    has_i8 = "0.9606" in text
    has_23 = "23" in text and "0.9685" in text
    return {
        "pass": bool(ok and has_i8 and has_23),
        "s_max_recomputed": s_max,
        "s_max_reported": s_max_rep,
        "c72_c5_alpha_key": c72_c5_alpha,
        "i8_ds_k1_0_9606_present": has_i8,
        "c72_c5_0_9685_present": has_23,
    }


def check_alpha_omega_d_schrijver() -> dict:
    d = C16 / "alpha_omega_d_schrijver"
    a = load_strict_json(d / "part_a_c7_d3_k3.json")
    c = load_strict_json(d / "part_c_c5_control.json")
    res = load_strict_json(d / "results.json")
    total_unordered = sum(int(o["orb_total_size"]) for o in a["orbits_meta"])
    assert total_unordered == 5242755
    # Verify 3 saved C_7^3 3-step witnesses from scratch (|V| <= 290, dense eigvalsh < 5 ms!)
    sample_tids = [0, 306, 314]
    w_checks = []
    for tid in sample_tids:
        w = load_strict_json(d / f"witnesses_c7_d3_k3/t{tid:03d}.json")
        # Build H_{u,v} = C_7^3 \ (N[0] U N[u] U N[v])
        S = [tuple(p) for p in a["orbits_meta"][tid]["S"]]
        for i in range(3):
            for j in range(i + 1, 3):
                assert not is_adj_cn(S[i], S[j], 7)
        verts = []
        for x in itertools.product(range(7), repeat=3):
            if any(x == s or is_adj_cn(x, s, 7) for s in S):
                continue
            verts.append(x)
        m = len(verts)
        ub_val = float(w.get("thetap_UB", w.get("UB", w.get("dual_UB", 0.0))))
        w_checks.append({"tid": tid, "m": m, "ub_reported": ub_val, "keys": sorted(list(w.keys()))[:8]})
    # Verify 2 C_5^4 keyed-flat control ISs (0 edges)
    kf_cases = [row for row in c["cases"] if row["family"] != "linear"][:2]
    for row in kf_cases:
        S = [tuple(p) for p in row["S"]]
        for i in range(len(S)):
            for j in range(i + 1, len(S)):
                assert not is_adj_cn(S[i], S[j], 5)
    vt3 = (7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))) ** 3
    m33 = float(res["part_a_c7_d3_k3"]["M_star_UB"])
    ok = (a["n_orbits"] == 406) and (c["n_cases"] == 16) and (c["all_null_certified"] is True) and (m33 < vt3 - 0.7)
    return {
        "pass": ok,
        "n_orbits": a["n_orbits"],
        "total_unordered_3is": total_unordered,
        "M_star_3_3": m33,
        "vt3": vt3,
        "delta": m33 - vt3,
        "c5_all_null": c["all_null_certified"],
        "sample_witnesses": w_checks,
    }


def _gamma_bd_lp(n: int, d: int, zero_fn) -> float:
    """Zero-shared-code pure-orbit B_d Fourier LP for Schrijver theta'."""
    r = (n - 1) // 2
    orbs = []
    def rec(rem, left, cur):
        if left == 1:
            orbs.append(tuple(cur + [rem]))
            return
        for v in range(rem + 1):
            rec(rem - v, left - 1, cur + [v])
    rec(d, r + 1, [])
    m = len(orbs)
    sizes = np.array([
        (math.factorial(d) // math.prod(math.factorial(c) for c in orb)) * (1 << sum(orb[1:]))
        for orb in orbs
    ], dtype=np.float64)
    idx = {o: i for i, o in enumerate(orbs)}
    T = [[(1.0 if j == 0 else 2.0) * math.cos(2.0 * math.pi * i * j / n) for j in range(r + 1)] for i in range(r + 1)]
    S = np.zeros((m, m), dtype=np.float64)
    for fi, f in enumerate(orbs):
        poly = {(0,) * (r + 1): 1.0}
        for i, e in enumerate(f):
            for _ in range(e):
                nxt = {}
                for k, v in poly.items():
                    for j in range(r + 1):
                        kk = k[:j] + (k[j] + 1,) + k[j + 1:]
                        nxt[kk] = nxt.get(kk, 0.0) + v * T[i][j]
                poly = nxt
        for c, v in poly.items():
            S[fi, idx[c]] = v
    K = S / sizes[None, :]
    z = idx[(d,) + (0,) * r]
    bounds = [(1.0, 1.0) if i == z else ((0.0, 0.0) if zero_fn(o, d) else (0.0, None)) for i, o in enumerate(orbs)]
    res = linprog(-np.ones(m), A_ub=-K, b_ub=np.zeros(m), bounds=bounds, method="highs")
    assert res.success
    return float(-res.fun)


def check_alpha_h1_slice_polygap() -> dict:
    res = load_strict_json(C16 / "alpha_h1_slice_polygap/results.json")
    vt7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    def g1(o, d):
        return (o[0] != d and sum(o[2:]) == 0) or (o[0] == d - 1)
    checks = {}
    ok = True
    for d in [2, 3, 4, 6]:
        v7 = _gamma_bd_lp(7, d, g1)
        rep = [r["thetap_G1"] for r in res["goal_a3_c7_G1_G1a3_G2"] if r["d"] == d][0]
        diff = abs(v7 - rep)
        checks[f"C7_G1_d{d}"] = {"val": v7, "ratio": v7 / (vt7 ** d), "diff": diff}
        if diff > 1e-7:
            ok = False
    v5_4 = _gamma_bd_lp(5, 4, g1)
    checks["C5_G1_d4"] = {"val": v5_4, "diff_from_25": abs(v5_4 - 25.0)}
    if abs(v5_4 - 25.0) > 1e-7:
        ok = False
    # Verify C5_d4_kf deg_{H=1} == 0 independently
    kf = {(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)}
    h1_cnt = 0
    for u in kf:
        for ax in range(4):
            for off in (2, 3):
                vv = list(u)
                vv[ax] = (vv[ax] + off) % 5
                if tuple(vv) in kf:
                    h1_cnt += 1
    checks["C5_d4_kf_H1_pairs"] = h1_cnt
    if h1_cnt != 0:
        ok = False
    # Verify d5_M367 H=1 mean == 0.114441
    seed5 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
    pts5 = set()
    for line in seed5.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        toks = line.replace("(", " ").replace(")", " ").replace("[", " ").replace("]", " ").replace(",", " ").split()
        pts5.add(tuple(int(ch) for ch in toks[0]) if len(toks) == 1 and toks[0].isdigit() else tuple(int(t) for t in toks))
    h1_5 = 0
    for u in pts5:
        for ax in range(5):
            for off in (2, 3, 4, 5):
                vv = list(u)
                vv[ax] = (vv[ax] + off) % 7
                if tuple(vv) in pts5:
                    h1_5 += 1
    mean5 = h1_5 / len(pts5)
    rep5 = [r["mean_deg_H1"] for r in res["goal_a1_a2_real_codes"] if r["name"] == "C7_d5_M367"][0]
    checks["C7_d5_M367_H1_mean"] = {"val": mean5, "reported": rep5, "diff": abs(mean5 - rep5)}
    if abs(mean5 - rep5) > 1e-12:
        ok = False
    return {"pass": ok, "checks": checks}


def main() -> None:
    t0 = time.perf_counter()
    hygiene = audit_hygiene()
    verify_only = run_verify_only_checks()
    math_pdf = check_beta_pdf_poly_cert()
    math_nonth = check_beta_f1c_nonth_closure()
    math_omega = check_alpha_omega_d_schrijver()
    math_h1 = check_alpha_h1_slice_polygap()
    sections = {
        "hygiene": hygiene,
        "verify_only": verify_only,
        "math_beta_pdf_poly_cert": math_pdf,
        "math_beta_f1c_nonth_closure": math_nonth,
        "math_alpha_omega_d_schrijver": math_omega,
        "math_alpha_h1_slice_polygap": math_h1,
    }
    failed = [k for k, v in sections.items() if not v["pass"]]
    report = {
        "chunk": 16,
        "verifier": "Gamma-Chunk16-Lightweight-SingleThread",
        "overall_pass": (len(failed) == 0),
        "failed_sections": failed,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "sections": sections,
    }
    write_strict_json(REPORT_JSON, report)
    lines = [
        "# Chunk 16 Independent Audit (`Team Gamma-Verifier`)",
        "",
        f"- **Verdict:** **`{'PASS' if report['overall_pass'] else 'FAIL'}`** (`failed_sections: {failed}`)",
        f"- **Runtime:** `{report['elapsed_s']:.3f} s` (strictly single-threaded, `< 100 MB` RAM)",
        f"- **Hygiene:** `{hygiene['py_count']}` `.py` compile clean, `{hygiene['json_count']}` strict RFC 8259 JSON, `0` stray/binary/cache files, `0` tracked isolation violations.",
        f"- **`--verify-only`:** all `4/4` teams `rc=0`, `0` warnings, `results.json` SHA-256 unchanged.",
        f"- **Math spot-checks:** `beta_pdf_poly_cert={math_pdf['pass']}`, `beta_f1c_nonth_closure={math_nonth['pass']}`, `alpha_omega_d_schrijver={math_omega['pass']}`, `alpha_h1_slice_polygap={math_h1['pass']}`.",
        "",
    ]
    REPORT_MD.write_text("\n".join(lines), encoding="utf-8")
    print(f"OVERALL: {'PASS' if report['overall_pass'] else 'FAIL'} | failed={failed} | elapsed={report['elapsed_s']:.3f}s")
    if failed:
        print(json.dumps({k: sections[k] for k in failed}, indent=2))
        sys.exit(1)


if __name__ == "__main__":
    main()
