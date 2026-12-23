#!/usr/bin/env python3
"""Independent zero-shared-code Gamma-Verifier audit for Chunk 23.

Strictly single-threaded, lightweight (<35 MB RAM), zero multiprocessing,
zero dense N>500 matrices, zero imports from any Chunk 23 team folder.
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
C23 = HERE.parent
REPO = C23.parents[3]
REPORT_JSON = HERE / "gamma_chunk23_report.json"
REPORT_MD = HERE / "REPORT.md"

PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
TEAMS = [
    "alpha_kernel_projection_idempotence",
    "beta_h8_nonpolar_poset_and_clique_functor",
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
    py_files = sorted(C23.rglob("*.py"))
    json_files = sorted(C23.rglob("*.json"))
    bad_suffixes = {".pyc", ".dylib", ".so", ".o", ".a", ".c", ".npz", ".npy", ".log", ".stdout"}
    stray = []
    for p in sorted(C23.rglob("*")):
        rel = str(p.relative_to(C23))
        if p.name == "__pycache__" or p.suffix in bad_suffixes or " 2." in p.name or " 3." in p.name:
            stray.append(rel)
    compile_fail = []
    ast_bad = []
    with tempfile.TemporaryDirectory() as td:
        for idx, p in enumerate(py_files):
            try:
                py_compile.compile(str(p), cfile=os.path.join(td, f"mod_{idx}.pyc"), doraise=True)
            except Exception as e:
                compile_fail.append(f"{p.relative_to(C23)}: {e}")
            tree = ast.parse(p.read_text(encoding="utf-8"))
            for node in ast.walk(tree):
                if isinstance(node, ast.keyword) and node.arg == "allow_nan":
                    if isinstance(node.value, ast.Constant) and node.value.value is True:
                        ast_bad.append(f"{p.relative_to(C23)}: allow_nan=True")
                if isinstance(node, ast.keyword) and node.arg == "time_limit":
                    ast_bad.append(f"{p.relative_to(C23)}: time_limit")
                if isinstance(node, ast.Import):
                    for al in node.names:
                        if al.name == "multiprocessing" or al.name.startswith("multiprocessing."):
                            ast_bad.append(f"{p.relative_to(C23)}: import {al.name}")
                if isinstance(node, ast.ImportFrom):
                    if node.module and (node.module == "multiprocessing" or "ProcessPool" in node.module):
                        ast_bad.append(f"{p.relative_to(C23)}: from {node.module}")
    json_fail = []
    for p in json_files:
        try:
            load_strict_json(p)
        except Exception as e:
            json_fail.append(f"{p.relative_to(C23)}: {e}")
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
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk22/",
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
        tdir = C23 / team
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


def _alpha_direct_check(pts: list[tuple[int, ...]], q: int, d: int) -> dict[str, float]:
    """Independent check using direct spatial-domain 2^d-clique sums (NOT FFT convolution)."""
    n_tot = q ** d
    m = float(len(pts))
    ind = np.zeros((q,) * d, dtype=np.float64)
    for p in pts:
        ind[p] = 1.0
    F = np.fft.fftn(ind)
    r = (q - 1) // 2
    b0_nz = np.zeros((q,) * d, dtype=bool)
    for idx in itertools.product(range(q), repeat=d):
        if any(idx) and all(min(c, q - c) <= r - 1 for c in idx):
            b0_nz[idx] = True

    p_I = np.fft.ifftn(F * (~b0_nz)).real
    u_I = np.fft.ifftn(F * b0_nz).real

    # Direct spatial-domain 2^d-clique sum: y_p[v] = sum_{s in {0,1}^d} p_I[(v + s) mod q]
    y_p = np.zeros((q,) * d, dtype=np.float64)
    for shift in itertools.product((0, 1), repeat=d):
        shifted = p_I
        for ax, sh in enumerate(shift):
            if sh:
                shifted = np.roll(shifted, -1, axis=ax)
        y_p += shifted

    neg_l1 = float(np.sum(np.abs(p_I[p_I < 0.0])) / m)
    clique_overshoot_p = float(np.max(y_p) - 1.0)
    psi_p = float(np.sum(y_p ** 2) / (float(1 << d) * m))
    phi_p = float(np.sum(p_I ** 2) / m)
    e_edge_p = float(psi_p - phi_p)

    # Real-space normalized L2 norms (equivalent to Parseval / sqrt(q^d * M))
    norm_u = float(np.linalg.norm(u_I) / math.sqrt(m))
    p2_b0_spec = np.fft.fftn(p_I ** 2) * b0_nz
    norm_p2_b0 = float(np.linalg.norm(p2_b0_spec) / math.sqrt(float(n_tot) * m))
    e_add_norm = float(np.sum(np.abs(F) ** 4) / (float(n_tot) * (m ** 3)))

    return {
        "norm_u": norm_u,
        "norm_p2_B0": norm_p2_b0,
        "neg_L1": neg_l1,
        "clique_overshoot_p": clique_overshoot_p,
        "E_edge_p": e_edge_p,
        "E_add_over_M3": e_add_norm,
    }


def check_alpha_independent() -> dict[str, Any]:
    res = load_strict_json(C23 / "alpha_kernel_projection_idempotence" / "results.json")
    by_name = {r["name"]: r for r in res["codes"]}

    cal_path = REPO / "scripts/calibration_suite.py"
    spec = importlib.util.spec_from_file_location("cal_gamma23_ro", cal_path)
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
    all_ok = True
    detail = {}
    keys = ("norm_u", "norm_p2_B0", "neg_L1", "clique_overshoot_p", "E_edge_p", "E_add_over_M3")
    for name, q, d, pts in cases:
        chk = _alpha_direct_check(pts, q, d)
        rep = by_name[name]
        errs = {k: abs(chk[k] - rep[k]) for k in keys}
        ce = max(errs.values())
        max_err = max(max_err, ce)
        ok = ce < 1e-11
        all_ok = all_ok and ok
        detail[name] = {"pass": ok, "max_err": ce}

    # Verify all 5 C_5 codes are null to < 1e-11
    c5_ok = all(
        max(r["norm_u"], r["norm_p2_B0"], r["neg_L1"], abs(r["clique_overshoot_p"]), abs(r["E_edge_p"])) < 1e-11
        for r in res["codes"] if r["q"] == 5
    )
    all_ok = all_ok and c5_ok
    return {"pass": all_ok, "max_abs_diff": max_err, "c5_all_null_ok": c5_ok, "codes": detail}


def _cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def _comp(A: np.ndarray) -> np.ndarray:
    return (1 - A - np.eye(A.shape[0], dtype=np.int64)).astype(np.int64)


def _h8() -> np.ndarray:
    qr = {(x * x) % 17 for x in range(1, 17)}
    p17 = np.zeros((17, 17), dtype=np.int64)
    for i in range(17):
        for j in range(17):
            if i != j and ((i - j) % 17) in qr:
                p17[i, j] = 1
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    return _comp(p17[np.ix_(s8, s8)])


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


def _sprod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    P = np.kron(A + np.eye(A.shape[0], dtype=np.int64), B + np.eye(B.shape[0], dtype=np.int64))
    P -= np.eye(P.shape[0], dtype=np.int64)
    return (P > 0).astype(np.int64)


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


def check_beta_independent() -> dict[str, Any]:
    res = load_strict_json(C23 / "beta_h8_nonpolar_poset_and_clique_functor" / "results.json")
    pa = res["part_a_h8_poset"]
    pb = res["part_b_clique_functor"]

    c5 = _cycle(5)
    c7 = _cycle(7)
    cb7 = _comp(c7)
    h8 = _h8()
    hb8 = _comp(h8)
    g27 = _g27()

    # 1. Verify H_8 <= C_7 co-homomorphism f0
    f0 = pa["canon_H8_le_C7"][0]
    cohom_ok = True
    for i in range(8):
        for j in range(i + 1, 8):
            if h8[i, j] == 0:
                if f0[i] == f0[j] or c7[f0[i], f0[j]] == 1:
                    cohom_ok = False

    # 2. Verify zero-conflict independence of every reported cross-product witness
    cross_mats = {
        "H_8 x C_7": _sprod(h8, c7),
        "Hbar_8 x C_7": _sprod(hb8, c7),
        "H_8 x Cbar_7": _sprod(h8, cb7),
        "H_8 x Hbar_8": _sprod(h8, hb8),
        "H_8 x C_5": _sprod(h8, c5),
        "Hbar_8 x C_5": _sprod(hb8, c5),
        "H_8^2": _sprod(h8, h8),
        "Hbar_8^2": _sprod(hb8, hb8),
        "C_7^2": _sprod(c7, c7),
        "C_7 x Cbar_7": _sprod(c7, cb7),
        "Cbar_7^2": _sprod(cb7, cb7),
    }
    wits_ok = True
    for gn, info in pa["cross_product_alphas"].items():
        ws = info["witness"]
        if len(ws) != info["alpha"] or len(set(ws)) != len(ws):
            wits_ok = False
            continue
        sub = cross_mats[gn][np.ix_(ws, ws)]
        if int(np.sum(np.triu(sub, k=1))) != 0:
            wits_ok = False

    # 3. Verify |K(C_7 x Cbar_7)| == 49 == 7 * 7 and Kronecker match
    cl_c7 = _max_cliques(c7)
    cl_cb7 = _max_cliques(cb7)
    cl_prod = _max_cliques(cross_mats["C_7 x Cbar_7"])
    exp_prod = {tuple(sorted(a * 7 + b for a in ca for b in cb)) for ca in cl_c7 for cb in cl_cb7}
    kron_ok = (len(cl_c7) == 7) and (len(cl_cb7) == 7) and (len(cl_prod) == 49) and (set(cl_prod) == exp_prod)

    # 4. Verify G_27 incidence rank == 21 and W^* recon on C_5, C_7, Cbar_7 < 1e-11
    cl_g27 = _max_cliques(g27)
    B_g27 = np.zeros((27, len(cl_g27)), dtype=np.float64)
    for j, cl in enumerate(cl_g27):
        for i in cl:
            B_g27[i, j] = 1.0
    g27_rk = int(np.linalg.matrix_rank(B_g27))
    g27_ok = (g27_rk == 21) and (pb["incidence_spectra"]["G_27"]["rank"] == 21)

    recon_errs = {}
    recon_ok = True
    for gn, A, c_val in [
        ("C_5", c5, (math.sqrt(5.0) - 1.0) / 2.0),
        ("C_7", c7, 1.0 / (1.0 + 2.0 * math.cos(2.0 * math.pi / 7.0))),
        ("Cbar_7", cb7, 1.0 / (2.0 * math.cos(math.pi / 7.0))),
    ]:
        cls = _max_cliques(A)
        n = A.shape[0]
        B = np.zeros((n, len(cls)), dtype=np.float64)
        for j, cl in enumerate(cls):
            for i in cl:
                B[i, j] = 1.0
        X = (np.eye(n) + c_val * _comp(A)) / float(n)
        Bi = np.linalg.inv(B)
        W = Bi @ X @ Bi.T
        err = float(np.linalg.norm(B @ W @ B.T - X, ord="fro"))
        recon_errs[gn] = err
        if err >= 1e-11:
            recon_ok = False

    # 5. Verify dual_nonneg_collapse_check on C_7 and Cbar_7
    def _forces_diag(A: np.ndarray, cls: list[tuple[int, ...]]) -> bool:
        for i in range(len(cls)):
            for j in range(i + 1, len(cls)):
                if not any(u != v and A[u, v] == 0 for u in cls[i] for v in cls[j]):
                    return False
        return True

    collapse_ok = _forces_diag(c7, cl_c7) and _forces_diag(cb7, cl_cb7)

    ok = cohom_ok and wits_ok and kron_ok and g27_ok and recon_ok and collapse_ok
    return {
        "pass": ok,
        "cohom_H8_le_C7_ok": cohom_ok,
        "all_11_witnesses_zero_conflict": wits_ok,
        "kronecker_C7xCbar7_49_ok": kron_ok,
        "G27_B_rank": g27_rk,
        "G27_rank_ok": g27_ok,
        "W_recon_errs": recon_errs,
        "recon_ok": recon_ok,
        "collapse_C7_Cbar7_ok": collapse_ok,
    }


def main() -> None:
    t0 = time.perf_counter()
    hyg = check_hygiene()
    vo = check_verify_only()
    alpha = check_alpha_independent()
    beta = check_beta_independent()
    dt = round(time.perf_counter() - t0, 3)

    failed = [k for k, v in (("hygiene", hyg), ("verify_only", vo), ("alpha_spatial", alpha), ("beta_poset", beta)) if not v["pass"]]
    overall = "PASS" if not failed else "FAIL"
    report = {
        "overall": overall,
        "failed": failed,
        "runtime_seconds": dt,
        "hygiene": hyg,
        "verify_only": vo,
        "alpha_independent_spatial": alpha,
        "beta_independent_poset": beta,
    }
    write_strict_json(REPORT_JSON, report)
    jsha = sha256_file(REPORT_JSON)
    md = [
        "# Chunk 23 — Independent `Gamma-Verifier` Audit",
        "",
        f"- **Verdict:** `{overall}` (`failed={failed}`)",
        f"- **Runtime:** `{dt:.3f} s` (single-threaded, zero shared code)",
        f"- **`gamma_chunk23_report.json` SHA-256:** `{jsha}`",
        "",
        f"- **Hygiene:** `pass={hyg['pass']}` (`py={hyg['py_count']}`, `json={hyg['json_count']}`, `stray={hyg['stray']}`, `violations={hyg['protected_violations']}`)",
        f"- **Verify-only SHA invariance:** `pass={vo['pass']}`",
        f"- **Alpha independent spatial-domain check:** `pass={alpha['pass']}` (`max_abs_diff={alpha['max_abs_diff']:.3e}`, `c5_all_null_ok={alpha['c5_all_null_ok']}`)",
        f"- **Beta independent poset & clique check:** `pass={beta['pass']}` (`H8<=C7={beta['cohom_H8_le_C7_ok']}`, `wits={beta['all_11_witnesses_zero_conflict']}`, `kron49={beta['kronecker_C7xCbar7_49_ok']}`, `G27_rk={beta['G27_B_rank']}`, `collapse={beta['collapse_C7_Cbar7_ok']}`)",
    ]
    REPORT_MD.write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"OVERALL: {overall} | failed={failed} | runtime={dt:.3f}s | sha256={jsha}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
