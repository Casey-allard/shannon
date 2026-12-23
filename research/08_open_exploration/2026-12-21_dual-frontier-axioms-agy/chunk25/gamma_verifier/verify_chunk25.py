#!/usr/bin/env python3
"""Independent zero-shared-code Gamma-Verifier audit for Chunk 25.

Strictly single-threaded, lightweight (<35 MB RAM), zero multiprocessing,
zero dense N>500 matrices, zero imports from any Chunk 25 team folder.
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

HERE = pathlib.Path(__file__).resolve().parent
C25 = HERE.parent
REPO = C25.parents[3]
REPORT_JSON = HERE / "gamma_chunk25_report.json"
REPORT_MD = HERE / "REPORT.md"

PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
TEAMS = [
    "alpha_constrained_Q_floor_with_positivity",
    "beta_clique_space_mixed_norms_and_vtK_atlas",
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
    py_files = sorted(C25.rglob("*.py"))
    json_files = sorted(C25.rglob("*.json"))
    bad_suffixes = {".pyc", ".dylib", ".so", ".o", ".a", ".c", ".npz", ".npy", ".log", ".stdout"}
    stray = []
    for p in sorted(C25.rglob("*")):
        rel = str(p.relative_to(C25))
        if p.name == "__pycache__" or p.suffix in bad_suffixes or " 2." in p.name or " 3." in p.name:
            stray.append(rel)
    compile_fail = []
    ast_bad = []
    with tempfile.TemporaryDirectory() as td:
        for idx, p in enumerate(py_files):
            try:
                py_compile.compile(str(p), cfile=os.path.join(td, f"mod_{idx}.pyc"), doraise=True)
            except Exception as e:
                compile_fail.append(f"{p.relative_to(C25)}: {e}")
            tree = ast.parse(p.read_text(encoding="utf-8"))
            for node in ast.walk(tree):
                if isinstance(node, ast.keyword) and node.arg == "allow_nan":
                    if isinstance(node.value, ast.Constant) and node.value.value is True:
                        ast_bad.append(f"{p.relative_to(C25)}: allow_nan=True")
                if isinstance(node, ast.keyword) and node.arg == "time_limit":
                    ast_bad.append(f"{p.relative_to(C25)}: time_limit")
                if isinstance(node, ast.Import):
                    for al in node.names:
                        if al.name == "multiprocessing" or al.name.startswith("multiprocessing."):
                            ast_bad.append(f"{p.relative_to(C25)}: import {al.name}")
                if isinstance(node, ast.ImportFrom):
                    if node.module and (node.module == "multiprocessing" or "ProcessPool" in node.module):
                        ast_bad.append(f"{p.relative_to(C25)}: from {node.module}")
    json_fail = []
    for p in json_files:
        try:
            load_strict_json(p)
        except Exception as e:
            json_fail.append(f"{p.relative_to(C25)}: {e}")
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
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk24/",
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
        tdir = C25 / team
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


def _build_bge1_basis(q: int, d: int) -> tuple[np.ndarray, np.ndarray, float, float]:
    vt = math.sqrt(5.0) if q == 5 else 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    vt_d = vt ** d
    n = q ** d
    rr = (q - 1) // 2
    b0 = np.zeros((q,) * d, dtype=bool)
    seen = set()
    reps = []
    for idx in itertools.product(range(q), repeat=d):
        if all(min(c, q - c) <= rr - 1 for c in idx):
            if any(idx):
                b0[idx] = True
        else:
            neg = tuple((-c) % q for c in idx)
            if idx not in seen and neg not in seen:
                seen.add(idx)
                seen.add(neg)
                reps.append(idx)
    coords = np.array(list(itertools.product(range(q), repeat=d)), dtype=np.float64)
    M = np.zeros((n, 2 * len(reps)), dtype=np.float64)
    for j, xi in enumerate(reps):
        ang = (2.0 * math.pi / float(q)) * (coords @ np.array(xi, dtype=np.float64))
        M[:, 2 * j] = np.cos(ang)
        M[:, 2 * j + 1] = np.sin(ang)
    return M, b0, vt_d, vt_d / float(n)


def _direct_clique_sum(arr: np.ndarray, d: int) -> np.ndarray:
    y = np.zeros_like(arr)
    for sh in itertools.product((0, 1), repeat=d):
        t = arr
        for ax, s in enumerate(sh):
            if s:
                t = np.roll(t, -1, axis=ax)
        y += t
    return y


def _eval_Q(g: np.ndarray, b0: np.ndarray) -> float:
    fh = np.fft.fftn(g * g)
    ps = np.abs(fh) ** 2
    return float(np.sum(ps[b0]) / (np.sum(ps) - ps.flat[0]))


def check_alpha_independent() -> dict[str, Any]:
    res = load_strict_json(C25 / "alpha_constrained_Q_floor_with_positivity" / "results.json")
    max_err = 0.0
    max_viol = 0.0
    all_ok = True

    for gn in ("C_5^2", "C_7^2", "C_7^3"):
        d_info = res["part_a_Q0_manifold"][gn]
        q, d = d_info["q"], d_info["d"]
        M, b0, vt_d, c = _build_bge1_basis(q, d)
        two_dc = float(1 << d) * c
        for mode, field in (("max_Phi_box_on_Q0", "Phi_box"), ("max_Phi_both_on_Q0", "Phi_both")):
            z = np.array(d_info[mode]["best_z"], dtype=np.float64)
            rep_m = d_info[mode]["best_metrics"]
            g = (M @ z).reshape((q,) * d)
            qv = _eval_Q(g, b0)
            mn, mx = float(np.min(g)), float(np.max(g))
            t_box = min(c / (-mn), (1.0 - c) / mx)
            phi_box = float(c + t_box * t_box * np.sum(g * g) / vt_d)
            yg = _direct_clique_sum(g, d)
            t_both = min(c / (-mn), (1.0 - two_dc) / float(np.max(yg)))
            phi_both = float(c + t_both * t_both * np.sum(g * g) / vt_d)
            val = phi_both if field == "Phi_both" else phi_box
            err = max(abs(qv - rep_m["Q_d"]), abs(val - rep_m[field]))
            max_err = max(max_err, err)
            if err > 1e-10:
                all_ok = False

    # Trade-off feasibility verification
    for gn in ("C_7^2", "C_7^3"):
        q = 7
        d = int(gn.split("^")[1])
        M, b0, vt_d, c = _build_bge1_basis(q, d)
        for row in res["part_b_tradeoff_curves"][gn]:
            if not row["feasible_hit_target"]:
                continue
            z = np.array(row["z_feas"], dtype=np.float64)
            g = (M @ z).reshape((q,) * d)
            x = c + g
            y = _direct_clique_sum(x, d)
            fx = np.fft.fftn(x)
            b0_v = float(np.max(np.abs(fx[b0])))
            min_v = max(0.0, -float(np.min(x)))
            cl_v = max(0.0, float(np.max(y)) - 1.0)
            mv = max(b0_v, min_v, cl_v)
            max_viol = max(max_viol, mv)
            phi_ex = float(np.sum(x * x) / vt_d)
            q_ex = _eval_Q(g, b0)
            err = max(abs(phi_ex - row["phi_exact"]), abs(q_ex - row["Q_d_exact"]))
            max_err = max(max_err, err)
            if mv > 1e-9 or err > 1e-10:
                all_ok = False

    return {"pass": all_ok, "max_err": max_err, "max_tradeoff_viol": max_viol}


def _cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def _comp(A: np.ndarray) -> np.ndarray:
    return (1 - A - np.eye(A.shape[0], dtype=np.int64)).astype(np.int64)


def _kneser(n: int, k: int) -> np.ndarray:
    subs = [set(s) for s in itertools.combinations(range(n), k)]
    m = len(subs)
    A = np.zeros((m, m), dtype=np.int64)
    for i in range(m):
        for j in range(i + 1, m):
            if not (subs[i] & subs[j]):
                A[i, j] = A[j, i] = 1
    return A


def _paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int64)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def _g27() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def inter(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        if u[0] == v[0] and u[0] in ("a", "b"):
            return False
        if {u[0], v[0]} == {"a", "b"}:
            return u[1] != v[1]
        if u[0] in ("a", "b") and v[0] == "c":
            return u[1] in (v[1], v[2])
        if u[0] == "c" and v[0] in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int64)
    for i in range(27):
        for j in range(27):
            if inter(verts[i], verts[j]):
                A[i, j] = 1
    return A


def _max_cliques(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    adj = [set(int(j) for j in range(n) if A[i, j] == 1) for i in range(n)]
    out: list[tuple[int, ...]] = []

    def bk(R: set[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            out.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & adj[v]))
        for v in list(P - adj[u]):
            bk(R | {v}, P & adj[v], X & adj[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    return sorted(out)


def _B_and_Bt(A: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    cls = _max_cliques(A)
    B = np.zeros((A.shape[0], len(cls)), dtype=np.float64)
    for j, cl in enumerate(cls):
        for i in cl:
            B[i, j] = 1.0
    dk = np.sum(B, axis=1)
    return B, (1.0 / np.sqrt(dk))[:, None] * B


def check_beta_independent() -> dict[str, Any]:
    res = load_strict_json(C25 / "beta_clique_space_mixed_norms_and_vtK_atlas" / "results.json")
    # 1. Verify ||B_tilde^T 1_I||_2^2 == |I| on C_7, Cbar_7, G_27
    c7 = _cycle(7)
    cb7 = _comp(c7)
    g27 = _g27()
    vi_ok = True
    for gn, A in (("C_7", c7), ("Cbar_7", cb7), ("G_27", g27)):
        _, Bt = _B_and_Bt(A)
        al = res["part_a_vI_checks"][gn]["alpha"]
        if abs(res["part_a_vI_checks"][gn]["norm_vI_sq"] - float(al)) > 1e-10:
            vi_ok = False
        # Direct check on C_7=[0,2,4], Cbar_7=[0,1]
        if gn == "C_7":
            ind = np.zeros(7); ind[[0, 2, 4]] = 1.0
            if abs(float(np.sum((Bt.T @ ind) ** 2)) - 3.0) > 1e-11:
                vi_ok = False
        if gn == "Cbar_7":
            ind = np.zeros(7); ind[[0, 1]] = 1.0
            if abs(float(np.sum((Bt.T @ ind) ** 2)) - 2.0) > 1e-11:
                vi_ok = False

    # 2. Check ge_psd >= alpha and CLARABEL/SCS diff < 1e-4 on C_5, C_7, Cbar_7, G_27
    alphas = {"C_5": 2.0, "C_7": 3.0, "Cbar_7": 2.0, "G_27": 6.0}
    ge_ok = True
    max_scs_d = 0.0
    for gn, al in alphas.items():
        r = res["part_a_phi_spec"]["ge_psd"][gn]
        if not r["feasible"] or r["val"] < al - 1e-5:
            ge_ok = False
        d = r["clarabel_scs_diff"]
        if d is None or d > 1e-4:
            ge_ok = False
        if d is not None:
            max_scs_d = max(max_scs_d, d)

    # 3. Independently verify rank(B) on Petersen, Paley_13, Kneser_7_2, G_27
    rk_ok = True
    rks = {}
    for gn, A in [
        ("Petersen", _kneser(5, 2)),
        ("Paley_13", _paley(13)),
        ("Kneser_7_2", _kneser(7, 2)),
        ("G_27", g27),
    ]:
        B, _ = _B_and_Bt(A)
        rk = int(np.linalg.matrix_rank(B))
        rks[gn] = rk
        if rk != res["part_b_atlas"][gn]["rank_B"]:
            rk_ok = False

    return {
        "pass": bool(vi_ok and ge_ok and rk_ok),
        "vI_ok": vi_ok,
        "ge_psd_ok": ge_ok,
        "max_scs_diff": max_scs_d,
        "ranks_checked": rks,
        "rk_ok": rk_ok,
    }


def main() -> None:
    t0 = time.perf_counter()
    hyg = check_hygiene()
    vo = check_verify_only()
    alpha = check_alpha_independent()
    beta = check_beta_independent()
    dt = round(time.perf_counter() - t0, 3)

    failed = [k for k, v in (("hygiene", hyg), ("verify_only", vo), ("alpha_Q", alpha), ("beta_spec", beta)) if not v["pass"]]
    overall = "PASS" if not failed else "FAIL"
    report = {
        "overall": overall,
        "failed": failed,
        "runtime_seconds": dt,
        "hygiene": hyg,
        "verify_only": vo,
        "alpha_independent_Q": alpha,
        "beta_independent_spec": beta,
    }
    write_strict_json(REPORT_JSON, report)
    jsha = sha256_file(REPORT_JSON)
    md = [
        "# Chunk 25 — Independent `Gamma-Verifier` Audit",
        "",
        f"- **Verdict:** `{overall}` (`failed={failed}`)",
        f"- **Runtime:** `{dt:.3f} s` (single-threaded, zero shared code)",
        f"- **`gamma_chunk25_report.json` SHA-256:** `{jsha}`",
        "",
        f"- **Hygiene:** `pass={hyg['pass']}` (`py={hyg['py_count']}`, `json={hyg['json_count']}`, `stray={hyg['stray']}`, `violations={hyg['protected_violations']}`)",
        f"- **Verify-only SHA invariance:** `pass={vo['pass']}`",
        f"- **Alpha independent `Q_d`/tradeoff check:** `pass={alpha['pass']}` (`max_err={alpha['max_err']:.3e}`, `max_viol={alpha['max_tradeoff_viol']:.3e}`)",
        f"- **Beta independent `phi_spec`/atlas check:** `pass={beta['pass']}` (`scs_diff={beta['max_scs_diff']:.3e}`, `ranks={beta['ranks_checked']}`)",
    ]
    REPORT_MD.write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"OVERALL: {overall} | failed={failed} | runtime={dt:.3f}s | sha256={jsha}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
