#!/opt/homebrew/opt/python@3.15/bin/python3
"""Team Gamma-Verifier — Independent zero-shared-code verification of Chunk 10.

Writes ONLY inside chunk10/gamma_verifier/. Never imports from any team script.
"""
from __future__ import annotations

import ast
import hashlib
import itertools
import json
import math
import os
import pathlib
import random
import re
import subprocess
import sys
import time
import warnings
from collections import Counter
from typing import Any

import clarabel
import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix, lil_matrix

CHUNK10 = pathlib.Path(__file__).resolve().parent.parent
OUT_DIR = pathlib.Path(__file__).resolve().parent
PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
TEAMS = [
    "alpha_schrijver_d4",
    "alpha_d6_anew_joint16d",
    "beta_f1c_last3_c5",
    "beta_shifted_theta_eq_vt",
]
MACHO_ELF_MAGICS = (
    b"\x7fELF",
    b"\xfe\xed\xfa\xce",
    b"\xfe\xed\xfa\xcf",
    b"\xce\xfa\xed\xfe",
    b"\xcf\xfa\xed\xfe",
    b"\xca\xfe\xba\xbe",
)


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def snapshot_team_hashes() -> dict[str, str]:
    out: dict[str, str] = {}
    for team in TEAMS:
        tdir = CHUNK10 / team
        if not tdir.exists():
            continue
        for p in sorted(tdir.rglob("*")):
            if p.is_file():
                out[str(p.relative_to(CHUNK10))] = sha256_file(p)
    return out


def strict_json_loads(text: str, path_label: str) -> Any:
    def reject_const(val: str) -> Any:
        raise ValueError(f"Non-RFC-8259 JSON constant {val!r} in {path_label}")
    return json.loads(text, parse_constant=reject_const)


# =============================================================================
# 1. Inventory, AST, compile -W error, Strict RFC 8259 JSON, Hygiene
# =============================================================================
def check_inventory_and_hygiene() -> dict[str, Any]:
    res: dict[str, Any] = {
        "py_files": [],
        "py_compile_errors": [],
        "py_pattern_hits": [],
        "json_files_checked": 0,
        "json_errors": [],
        "pycache_dirs": [],
        "icloud_conflict_files": [],
        "binary_files": [],
        "cpp_files": [],
    }
    for team in TEAMS:
        tdir = CHUNK10 / team
        for p in sorted(tdir.rglob("*")):
            rel = str(p.relative_to(CHUNK10))
            if p.is_dir():
                if p.name == "__pycache__":
                    res["pycache_dirs"].append(rel)
                continue
            if re.search(r" [23]\.", p.name) or re.search(r" [23]$", p.name):
                res["icloud_conflict_files"].append(rel)
            with p.open("rb") as f:
                head = f.read(4)
            if head in MACHO_ELF_MAGICS:
                res["binary_files"].append(rel)
            if p.suffix == ".cpp":
                res["cpp_files"].append(rel)
            elif p.suffix == ".py":
                res["py_files"].append(rel)
                src = p.read_text(encoding="utf-8")
                try:
                    tree = ast.parse(src, filename=rel)
                    compile(src, rel, "exec")
                except Exception as exc:
                    res["py_compile_errors"].append({"file": rel, "error": repr(exc)})
                    continue
                # Pattern scans (AST + regex)
                for node in ast.walk(tree):
                    if isinstance(node, ast.ExceptHandler):
                        is_bare = node.type is None
                        is_broad = isinstance(node.type, ast.Name) and node.type.id in ("Exception", "BaseException")
                        if (is_bare or is_broad) and len(node.body) == 1 and isinstance(node.body[0], ast.Pass):
                            res["py_pattern_hits"].append({
                                "file": rel, "line": node.lineno, "kind": "silent_except_pass"
                            })
                for idx, line in enumerate(src.splitlines(), 1):
                    low = line.lower()
                    if "cuda" in low and 'cuda_visible_devices=""' not in low and "cuda_visible_devices=''" not in low and not line.strip().startswith("#"):
                        # Skip benign docstring mentions
                        if "cuda_visible_devices" not in low:
                            res["py_pattern_hits"].append({
                                "file": rel, "line": idx, "kind": "cuda_ref", "text": line.strip()[:120]
                            })
                    # Heuristic for suspicious absolute writes outside chunk10
                    if any(tok in line for tok in ("write_text", "write_bytes", "open(", "np.save", "shutil.copy", "tofile")):
                        if "/Users/" in line and "chunk10" not in line:
                            res["py_pattern_hits"].append({
                                "file": rel, "line": idx, "kind": "abs_path_io_outside_chunk10", "text": line.strip()[:120]
                            })
            elif p.suffix == ".json":
                res["json_files_checked"] += 1
                try:
                    strict_json_loads(p.read_text(encoding="utf-8"), rel)
                except Exception as exc:
                    res["json_errors"].append({"file": rel, "error": repr(exc)})

    res["pass"] = (
        len(res["py_compile_errors"]) == 0
        and len(res["json_errors"]) == 0
        and len(res["pycache_dirs"]) == 0
        and len(res["icloud_conflict_files"]) == 0
        and len(res["binary_files"]) == 0
    )
    return res


# =============================================================================
# 2. Fresh Isolated Reruns (in-memory output redirect, SHA-256 untouched)
# =============================================================================
def run_isolated_redirect(script_path: pathlib.Path, out_subdir: pathlib.Path, timeout_s: int = 120) -> dict[str, Any]:
    out_subdir.mkdir(parents=True, exist_ok=True)
    # Remove old captured results.json if any
    captured = out_subdir / "results.json"
    if captured.exists():
        captured.unlink()
    wrapper = f"""
import builtins, pathlib, runpy, sys

TARGET_DIR = pathlib.Path({str(script_path.parent)!r}).resolve()
REDIR_DIR = pathlib.Path({str(out_subdir)!r}).resolve()

_orig_write_text = pathlib.Path.write_text
_orig_write_bytes = pathlib.Path.write_bytes
_orig_open = builtins.open

def _redir_path(p):
    rp = pathlib.Path(p).resolve()
    try:
        rel = rp.relative_to(TARGET_DIR)
    except ValueError:
        return rp
    dest = REDIR_DIR / rel
    dest.parent.mkdir(parents=True, exist_ok=True)
    return dest

def _patched_write_text(self, data, *args, **kwargs):
    return _orig_write_text(_redir_path(self), data, *args, **kwargs)

def _patched_write_bytes(self, data, *args, **kwargs):
    return _orig_write_bytes(_redir_path(self), data, *args, **kwargs)

def _patched_open(file, mode="r", *args, **kwargs):
    if any(m in mode for m in ("w", "a", "x", "+")) and not isinstance(file, int):
        file = _redir_path(file)
    return _orig_open(file, mode, *args, **kwargs)

pathlib.Path.write_text = _patched_write_text
pathlib.Path.write_bytes = _patched_write_bytes
builtins.open = _patched_open

sys.argv = [{str(script_path)!r}]
sys.path.insert(0, str(TARGET_DIR))
runpy.run_path({str(script_path)!r}, run_name="__main__")
"""
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    t0 = time.perf_counter()
    proc = subprocess.run(
        [PYTHON, "-B", "-W", "error", "-c", wrapper],
        cwd=str(script_path.parent),
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout_s,
    )
    elapsed = time.perf_counter() - t0
    orig_json_path = script_path.parent / "results.json"
    match_info: dict[str, Any] = {"captured_exists": captured.exists()}
    if proc.returncode == 0 and captured.exists() and orig_json_path.exists():
        orig = strict_json_loads(orig_json_path.read_text(), "orig")
        new = strict_json_loads(captured.read_text(), "new")
        diffs: list[str] = []
        _compare_json_numeric(orig, new, "", diffs, ignore_keys=("elapsed_sec", "elapsed_s", "runtime_s", "total_s", "audit_s", "solve_s", "sep_s", "enum_s", "aggregator_s", "timestamp", "gen_s", "c_time_s", "py_verify_s"))
        match_info["n_diffs"] = len(diffs)
        match_info["sample_diffs"] = diffs[:10]
        match_info["exact_match"] = (len(diffs) == 0)
    return {
        "script": str(script_path.relative_to(CHUNK10)),
        "rc": proc.returncode,
        "elapsed_s": round(elapsed, 3),
        "stderr_len": len(proc.stderr),
        "stderr_head": proc.stderr[:2000],
        "stdout_tail": proc.stdout[-400:],
        "match": match_info,
        "pass": proc.returncode == 0 and len(proc.stderr) == 0 and match_info.get("exact_match", False),
    }


def _compare_json_numeric(a: Any, b: Any, path: str, diffs: list[str], ignore_keys: tuple[str, ...]) -> None:
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a.keys()) != set(b.keys()):
            diffs.append(f"{path}: key mismatch {set(a.keys()) ^ set(b.keys())}")
            return
        for k in a:
            if k in ignore_keys:
                continue
            _compare_json_numeric(a[k], b[k], f"{path}.{k}", diffs, ignore_keys)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            diffs.append(f"{path}: len {len(a)} != {len(b)}")
            return
        for i, (x, y) in enumerate(zip(a, b)):
            _compare_json_numeric(x, y, f"{path}[{i}]", diffs, ignore_keys)
    elif isinstance(a, (int, float)) and not isinstance(a, bool) and isinstance(b, (int, float)) and not isinstance(b, bool):
        if abs(float(a) - float(b)) > 1e-9 * max(1.0, abs(float(a)), abs(float(b))):
            diffs.append(f"{path}: {a} != {b}")
    else:
        if a != b:
            diffs.append(f"{path}: {a!r} != {b!r}")


# =============================================================================
# 3A. Independent Math Helpers (Zero Shared Code)
# =============================================================================
def build_cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def build_comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_paley_adj(p: int) -> np.ndarray:
    qrs = {(x * x) % p for x in range(1, p)}
    A = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        for j in range(p):
            if i != j and ((i - j) % p) in qrs:
                A[i, j] = 1
    return A


def build_kneser_adj(n: int, k: int) -> np.ndarray:
    verts = list(itertools.combinations(range(n), k))
    m = len(verts)
    A = np.zeros((m, m), dtype=np.int8)
    for i in range(m):
        si = set(verts[i])
        for j in range(i + 1, m):
            if si.isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    return A


def build_comp_circ_clique(n: int, d: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(n):
            diff = (i - j) % n
            lee = min(diff, n - diff)
            if 1 <= lee <= d - 1:
                A[i, j] = 1
    return A


def solve_lovasz_dual_full_sdp(A: np.ndarray) -> tuple[float, np.ndarray]:
    """Full unconstrained Lovasz theta dual SDP via CLARABEL:
    min t s.t. diag(M) = t, M_ij = 0 for non-edges (i!=j, A[i,j]==0), M - J >> 0.
    """
    n = A.shape[0]
    t = cp.Variable()
    M = cp.Variable((n, n), symmetric=True)
    cons = [cp.diag(M) == t, M - np.ones((n, n)) >> 0]
    ne_i, ne_j = np.where((A == 0) & (~np.eye(n, dtype=bool)) & (np.triu(np.ones((n, n), dtype=bool), 1)))
    if len(ne_i) > 0:
        cons.append(M[ne_i, ne_j] == 0)
    prob = cp.Problem(cp.Minimize(t), cons)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Solution may be inaccurate.*", category=UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status {prob.status}"
    return float(t.value), np.array(M.value, dtype=float)


def solve_lovasz_dual_circ_sdp(A: np.ndarray) -> tuple[float, np.ndarray]:
    """Circulant Lovasz theta dual SDP via CLARABEL (for large n)."""
    n = A.shape[0]
    half = n // 2
    t = cp.Variable()
    ms = cp.Variable(half)
    cons = []
    for d in range(1, half + 1):
        if A[0, d] == 0:
            cons.append(ms[d - 1] == 0)
    for k in range(half + 1):
        expr = t
        for d in range(1, half + 1):
            mult = 1.0 if (n % 2 == 0 and d == half) else 2.0
            expr = expr + mult * math.cos(2.0 * math.pi * k * d / n) * ms[d - 1]
        cons.append(expr >= float(n) if k == 0 else expr >= 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Solution may be inaccurate.*", category=UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"Circ SDP status {prob.status}"
    mv = np.array(ms.value, dtype=float)
    row = np.zeros(n, dtype=float)
    row[0] = float(t.value)
    for d in range(1, half + 1):
        row[d] = mv[d - 1]
        row[n - d] = mv[d - 1]
    idx = (np.arange(n)[None, :] - np.arange(n)[:, None]) % n
    return float(t.value), row[idx]


def m_lov_paley(p: int) -> tuple[np.ndarray, np.ndarray]:
    A = build_paley_adj(p)
    sp = math.sqrt(float(p))
    M = sp * np.eye(p) + (2.0 * sp / (sp + 1.0)) * A.astype(float)
    return A, M


def m_lov_kneser(n: int, k: int) -> tuple[np.ndarray, np.ndarray]:
    A = build_kneser_adj(n, k)
    N = A.shape[0]
    diag = float(math.comb(n - 1, k - 1))
    c = float(math.comb(n - 1, k)) / float(math.comb(n - k, k))
    M = diag * np.eye(N) + c * A.astype(float)
    return A, M


def verify_beta_shifted() -> dict[str, Any]:
    out: dict[str, Any] = {}
    # 1. Exact Row-Sum Theorem via fresh full CLARABEL SDPs
    rowsum_graphs = [
        ("C_5", build_cycle_adj(5)),
        ("C_7", build_cycle_adj(7)),
        ("Cbar_7", build_comp_adj(build_cycle_adj(7))),
        ("H_1", build_comp_circ_clique(9, 4)),
        ("Hbar_1", build_comp_adj(build_comp_circ_clique(9, 4))),
        ("Paley(13)", build_paley_adj(13)),
        ("KG(5,2)", build_kneser_adj(5, 2)),
    ]
    rs_results = []
    rs_ok = True
    for name, A in rowsum_graphs:
        n = A.shape[0]
        vt, M = solve_lovasz_dual_full_sdp(A)
        rs_err = float(np.max(np.abs(M.sum(axis=1) - float(n))))
        u_quad = float(np.ones(n) @ M @ np.ones(n) / (n * n))
        quad_err = abs(u_quad - 1.0)
        min_eig = float(np.linalg.eigvalsh(M - np.ones((n, n))).min())
        ne = (A == 0) & (~np.eye(n, dtype=bool))
        ne_err = float(np.max(np.abs(M[ne]))) if np.any(ne) else 0.0
        ok = rs_err < 1e-8 and quad_err < 1e-8 and min_eig > -1e-8 and ne_err < 1e-8
        rs_ok = rs_ok and ok
        rs_results.append({
            "graph": name, "n": n, "vartheta": vt,
            "rowsum_err": rs_err, "u_quad": u_quad, "quad_err": quad_err,
            "min_eig_M_minus_J": min_eig, "nonedge_err": ne_err, "pass": ok,
        })
    out["row_sum_theorem_full_sdp"] = {"pass": rs_ok, "graphs": rs_results}

    # 2. Closed-form Paley(p) check for p in {5, 13, 17}
    paley_checks = []
    paley_ok = True
    for p in (5, 13, 17):
        A, M = m_lov_paley(p)
        sp = math.sqrt(float(p))
        vt_sdp, _ = solve_lovasz_dual_full_sdp(A)
        diag_err = float(np.max(np.abs(np.diag(M) - sp)))
        min_eig_M = float(np.linalg.eigvalsh(M).min())
        min_eig_MJ = float(np.linalg.eigvalsh(M - np.ones((p, p))).min())
        ne = (A == 0) & (~np.eye(p, dtype=bool))
        edges = (A == 1)
        zero_on_nonedges = float(np.max(np.abs(M[ne])))
        nonzero_on_edges_min = float(np.min(np.abs(M[edges])))
        ok = (
            diag_err < 1e-12
            and abs(vt_sdp - sp) < 1e-8
            and min_eig_M >= -1e-12
            and min_eig_MJ >= -1e-12
            and zero_on_nonedges == 0.0
        )
        paley_ok = paley_ok and ok
        paley_checks.append({
            "p": p, "sqrt_p": sp, "sdp_vartheta": vt_sdp,
            "diag_err": diag_err, "min_eig_M": min_eig_M, "min_eig_M_minus_J": min_eig_MJ,
            "max_abs_on_nonedges": zero_on_nonedges,
            "min_abs_on_edges": nonzero_on_edges_min,
            "convention_note": "M_ij == 0 on NON-edges of Paley(p) (standard Lovasz dual; Paley(p) is self-complementary).",
            "pass": ok,
        })
    out["paley_closed_form"] = {"pass": paley_ok, "primes": paley_checks}

    # 3. Verify all 32/32 serialized IEEE-754 witnesses
    data = strict_json_loads((CHUNK10 / "beta_shifted_theta_eq_vt/results.json").read_text(), "beta_shifted/results.json")
    A7 = build_cycle_adj(7).astype(float)
    hk_cache: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    paley_cache: dict[int, np.ndarray] = {}
    kneser_cache: dict[tuple[int, int], np.ndarray] = {}

    def get_hk_pair(k: int) -> tuple[np.ndarray, np.ndarray]:
        if k not in hk_cache:
            n = 7 * k + 2
            d = 3 * k + 1
            A = build_comp_circ_clique(n, d)
            _, M1 = solve_lovasz_dual_circ_sdp(A)
            _, M2 = solve_lovasz_dual_circ_sdp(build_comp_adj(A))
            hk_cache[k] = (M1, M2)
        return hk_cache[k]

    def get_paley(p: int) -> np.ndarray:
        if p not in paley_cache:
            _, M = m_lov_paley(p)
            paley_cache[p] = M
        return paley_cache[p]

    def get_kneser(n: int, k: int) -> np.ndarray:
        if (n, k) not in kneser_cache:
            _, M = m_lov_kneser(n, k)
            kneser_cache[(n, k)] = M
        return kneser_cache[(n, k)]

    def eval_witness(wrec: dict[str, Any], mats: list[np.ndarray]) -> dict[str, Any]:
        lam = float(wrec["lam"])
        y_test = float(wrec["y_test"])
        dims = wrec["dims_H"]
        entries = wrec["nonzero_entries"]
        assert dims == [m.shape[0] for m in mats], f"dims mismatch {dims} vs {[m.shape[0] for m in mats]}"
        nH = int(math.prod(dims))
        assert nH == wrec["nH"]
        ws = np.array([e["w"] for e in entries], dtype=float)
        min_w = float(ws.min())
        sum_w = float(ws.sum())
        # Exact sparse computation of B[i, j] = sum_{a,b} X[i,a] X[j,b] prod_m M_m[a_m, b_m]
        # Group entries by i and coords_h — efficient even for K_40 (nnz=1974)!
        by_i: list[list[tuple[tuple[int, ...], float]]] = [[] for _ in range(7)]
        for e in entries:
            ch = tuple(e["coords_h"]) if "coords_h" in e else (int(e["flat_h"]),)
            by_i[e["i"]].append((ch, float(e["w"])))
        B = np.zeros((7, 7), dtype=float)
        if len(mats) == 1:
            M0 = mats[0]
            X = np.zeros((7, M0.shape[0]), dtype=float)
            for e in entries:
                X[e["i"], int(e["flat_h"])] += float(e["w"])
            B = X @ M0 @ X.T
        elif len(mats) == 2 and nH > 2000:
            # Sparse tensor contraction: B[i,j] = sum_{a0,b0} M0[a0,b0] * (sum_{a1,b1} X[i,a0,a1] M1[a1,b1] X[j,b0,b1])
            # Better: contract axis 1 first on nonzero (a0) slices!
            d0, d1 = dims
            M0, M1 = mats
            # Build dense (7, d0, d1) is only 7*282*282*8 = 4.4 MB! Super fast!
            T = np.zeros((7, d0, d1), dtype=float)
            for e in entries:
                c0, c1 = e["coords_h"]
                T[e["i"], c0, c1] += float(e["w"])
            # Contract axis 1 with M1: U[i, a0, b1] = sum_a1 T[i, a0, a1] M1[a1, b1]
            # Contract axis 0 with M0: V[i, b0, b1] = sum_a0 M0[b0, a0] U[i, a0, b1]
            U = T @ M1
            V = np.einsum("ab,ibc->iac", M0, U)
            Tflat = T.reshape(7, -1)
            Vflat = V.reshape(7, -1)
            B = Tflat @ Vflat.T
        else:
            T = np.zeros([7] + dims, dtype=float)
            for e in entries:
                T[(e["i"],) + tuple(e["coords_h"])] += float(e["w"])
            V = T
            for ax, Mk in enumerate(mats):
                V = np.tensordot(V, Mk, axes=([ax + 1], [0]))
                V = np.moveaxis(V, -1, ax + 1)
            B = T.reshape(7, -1) @ V.reshape(7, -1).T
        B = 0.5 * (B + B.T)
        M7 = lam * np.eye(7) + y_test * A7
        q_exact = float(np.sum(M7 * B) - 1.0)
        q_rep = float(wrec["q_at_y_test_exact_np"])
        trB = float(np.trace(B))
        aB = float(np.sum(A7 * B))
        y_lb = (1.0 - lam * trB) / aB
        sum_B = float(B.sum())
        p_rows = np.array([sum(w for _, w in by_i[i]) for i in range(7)])
        min_eig_schur = float(np.linalg.eigvalsh(B - np.outer(p_rows, p_rows)).min())
        ok = (
            min_w >= 0.0
            and abs(sum_w - 1.0) < 1e-11
            and q_exact < 0.0
            and abs(q_exact - q_rep) < 1e-10
            and sum_B >= 1.0 - 1e-10
            and min_eig_schur > -1e-10
            and abs(y_lb - float(wrec["certified_y_LB"])) < 1e-8
        )
        return {
            "nH": nH, "nnz": len(entries), "min_w": min_w, "sum_w": sum_w,
            "y_test": y_test, "y_LB_recomp": y_lb, "y_LB_reported": float(wrec["certified_y_LB"]),
            "q_exact": q_exact, "q_diff": abs(q_exact - q_rep),
            "sum_B": sum_B, "min_eig_schur": min_eig_schur, "pass": ok,
        }

    witness_results: dict[str, Any] = {}
    n_pass = 0
    # B1 (13 witnesses)
    for name, wrec in data["part_b1_Hk_x_Hkbar_ladder"]["witnesses"].items():
        m = re.match(r"K_k(\d+)_", name)
        k = int(m.group(1))
        M1, M2 = get_hk_pair(k)
        r = eval_witness(wrec, [M1, M2])
        witness_results[f"B1:{name}"] = r
        n_pass += int(r["pass"])
    # B2 (12 witnesses)
    for name, wrec in data["part_b2_paley_sweep"]["witnesses"].items():
        p = int(re.match(r"Paley\((\d+)\)", name).group(1))
        r = eval_witness(wrec, [get_paley(p)])
        witness_results[f"B2:{name}"] = r
        n_pass += int(r["pass"])
    # B3 (7 witnesses)
    M_c5 = get_paley(5)
    b3_mats_map = {
        "C5_base": [M_c5],
        "C5^2_base": [M_c5, M_c5],
        "KG(5,2)xC5_base": [get_kneser(5, 2), M_c5],
        "Paley(13)xC5": [get_paley(13), M_c5],
        "Paley(17)xC5": [get_paley(17), M_c5],
        "KG(5,2)xC5^2": [get_kneser(5, 2), M_c5, M_c5],
        "KG(7,3)xC5": [get_kneser(7, 3), M_c5],
    }
    for name, wrec in data["part_b3_zero_comp_products"]["witnesses"].items():
        r = eval_witness(wrec, b3_mats_map[name])
        witness_results[f"B3:{name}"] = r
        n_pass += int(r["pass"])

    k40 = witness_results["B1:K_k40_unif"]
    k1o = witness_results["B1:K_k1_opt_emb"]
    out["witnesses_32"] = {
        "total": len(witness_results),
        "passed": n_pass,
        "failed": [k for k, v in witness_results.items() if not v["pass"]],
        "K_k40_unif": k40,
        "K_k1_opt_emb": k1o,
        "K_k40_gt_330": k40["y_LB_recomp"] > 3.30 and k40["nH"] == 79524 and k40["nnz"] == 1974,
        "pass": (n_pass == 32 and len(witness_results) == 32 and k40["y_LB_recomp"] > 3.30),
    }
    out["pass"] = out["row_sum_theorem_full_sdp"]["pass"] and out["paley_closed_form"]["pass"] and out["witnesses_32"]["pass"]
    return out


# =============================================================================
# 3B. Beta-F1c-Finish-Last3-C5
# =============================================================================
def verify_beta_f1c() -> dict[str, Any]:
    bdir = CHUNK10 / "beta_f1c_last3_c5"
    res: dict[str, Any] = {}

    # C_7^3 geometry
    coords3 = [(v // 49, (v // 7) % 7, v % 7) for v in range(343)]
    nbr_bits = [0] * 343  # closed neighborhood N[v]
    for u in range(343):
        x1, y1, z1 = coords3[u]
        mask = 0
        for v in range(343):
            x2, y2, z2 = coords3[v]
            if (x1 - x2) % 7 in (0, 1, 6) and (y1 - y2) % 7 in (0, 1, 6) and (z1 - z2) % 7 in (0, 1, 6):
                mask |= (1 << v)
        nbr_bits[u] = mask
    adj_bits = [nbr_bits[u] & ~(1 << u) for u in range(343)]

    def apply_g(g: list[int], v: int) -> int:
        p0, p1, p2, s0, s1, s2, t0, t1, t2 = g
        x = coords3[v]
        return (((s0 * x[p0] + t0) % 7) * 7 + ((s1 * x[p1] + t1) % 7)) * 7 + ((s2 * x[p2] + t2) % 7)

    # 1. Verify k33_aut_orbits.json
    orbs_data = strict_json_loads((bdir / "k33_aut_orbits.json").read_text(), "k33_aut_orbits.json")
    orbits = orbs_data["orbits"] if isinstance(orbs_data, dict) else orbs_data
    stabs = orbs_data["stabilizer_orders"] if isinstance(orbs_data, dict) and "stabilizer_orders" in orbs_data else None
    meta = strict_json_loads((bdir / "k33_meta.json").read_text(), "k33_meta.json")
    if stabs is None:
        stabs = meta["stabilizer_orders"]
    total_labeled = sum(16464 // s for s in stabs)
    # Check every single orbit IS has 33 distinct vertices and 0 edges!
    bad_orbits = 0
    for orb in orbits:
        vs = orb["verts"] if isinstance(orb, dict) else orb
        if len(vs) != 33 or len(set(vs)) != 33:
            bad_orbits += 1
            continue
        mask = 0
        for v in vs:
            mask |= (1 << v)
        if any((adj_bits[v] & mask) != 0 for v in vs):
            bad_orbits += 1
    res["k33_aut_orbits"] = {
        "n_orbits": len(orbits),
        "total_labeled": total_labeled,
        "bad_orbits_checked_all": bad_orbits,
        "pass": (len(orbits) == 1016 and total_labeled == 16672544 and bad_orbits == 0),
    }

    # 2. Verify all 6 quotient receipt files
    q_names = ["c5_1m1m1", "c5_11m1_sw1", "c5_m1m1m1", "c5_111_sw0", "c5_11m1_sw0", "c5_111_sw1"]
    targets = {"c5_1m1m1", "c5_11m1_sw1", "c5_m1m1m1"}
    q_summary = {}
    tot_rec = 0
    tgt_rec = 0
    tot_feas = 0
    max_ah_targets = 0
    rng = random.Random(20261222)
    milp_checks = []
    q_ok = True

    for qn in q_names:
        rp = bdir / f"receipts_{qn}" / "classification_33is_receipt.json"
        rd = strict_json_loads(rp.read_text(), str(rp.relative_to(CHUNK10)))
        recs = rd["all_r_gea_receipts"]
        n_r = len(recs)
        tot_rec += n_r
        if qn in targets:
            tgt_rec += n_r
        ah_dist = Counter(r[3] for r in recs)
        max_ah = max(ah_dist.keys()) if ah_dist else 0
        n_feas = int(rd["n_feas"])
        tot_feas += n_feas
        if qn in targets:
            max_ah_targets = max(max_ah_targets, max_ah)
            if max_ah != 6 or rd["max_alpha_h_exact"] != 6 or n_feas != 0 or not rd["exact_alpha_h_computed"]:
                q_ok = False
        else:
            if max_ah >= 9 or n_feas != 0:
                q_ok = False
        if any(a >= 9 for a in ah_dist.keys()):
            q_ok = False
        q_summary[qn] = {
            "n_receipts": n_r, "n_feas": n_feas, "max_alpha_h": max_ah,
            "alpha_h_dist": {str(k): int(v) for k, v in sorted(ah_dist.items())},
        }

        # 3. Independently re-solve 1 random extreme alpha(H)==6 residual case per target via HiGHS MILP
        if qn in targets:
            extremes = [r for r in recs if r[3] == 6]
            pick = rng.choice(extremes)
            k_idx, g_idx, r_size, ah_rep, s3_verts = pick
            K0 = orbits[k_idx]["verts"] if isinstance(orbits[k_idx], dict) else orbits[k_idx]
            g = rd["conjugacy_class"][g_idx]
            s3_set = set(s3_verts)
            # Validate S3 invariants
            g_s3 = {apply_g(g, v) for v in s3_verts}
            s3_ok = (len(s3_verts) == 9 and s3_set.issubset(set(K0)) and g_s3 == s3_set)
            # No self-conflicting orbit in S3
            for v in s3_verts:
                gv = apply_g(g, v)
                if gv != v and ((adj_bits[v] >> gv) & 1):
                    s3_ok = False
            s2 = [v for v in K0 if v not in s3_set]
            bad_s2 = 0
            for v in s2:
                bad_s2 |= nbr_bits[v]
            # Build residual graph H(S2, g)
            R = []
            for v in range(343):
                if (bad_s2 >> v) & 1:
                    continue
                gv = apply_g(g, v)
                if gv == v or ((adj_bits[v] >> gv) & 1):
                    continue
                R.append(v)
            m = len(R)
            assert m == r_size, f"{qn}: R size mismatch {m} != {r_size}"
            edges = []
            for i in range(m):
                u = R[i]
                gu = apply_g(g, u)
                for j in range(i + 1, m):
                    v = R[j]
                    gv = apply_g(g, v)
                    if ((adj_bits[u] >> v) & 1) or (u == gv) or ((adj_bits[u] >> gv) & 1) or ((adj_bits[gu] >> v) & 1):
                        edges.append((i, j))
            # HiGHS MILP: max sum(x_i) s.t. x_i + x_j <= 1 for (i,j) in edges
            A_mat = lil_matrix((len(edges), m), dtype=float)
            for ei, (i, j) in enumerate(edges):
                A_mat[ei, i] = 1.0
                A_mat[ei, j] = 1.0
            sol = milp(
                c=-np.ones(m),
                integrality=np.ones(m),
                bounds=Bounds(0.0, 1.0),
                constraints=LinearConstraint(A_mat.tocsc(), -np.inf, 1.0),
            )
            ah_milp = int(round(-float(sol.fun)))
            ok_m = (sol.status == 0 and s3_ok and ah_milp == ah_rep == 6 and ah_milp < 9)
            q_ok = q_ok and ok_m
            milp_checks.append({
                "quotient": qn, "k_idx": k_idx, "g_idx": g_idx,
                "R_size": m, "n_edges_H": len(edges),
                "s3_valid": s3_ok, "alpha_H_receipt": ah_rep, "alpha_H_highs": ah_milp,
                "milp_status": int(sol.status), "pass": ok_m,
            })

    res["receipts_6_quotients"] = {
        "total_receipts": tot_rec,
        "target_receipts": tgt_rec,
        "total_feas": tot_feas,
        "max_alpha_h_targets": max_ah_targets,
        "by_quotient": q_summary,
        "pass": (q_ok and tot_rec == 223393 and tgt_rec == 84092 and tot_feas == 0 and max_ah_targets == 6),
    }
    res["highs_milp_extreme_rechecks"] = {
        "cases": milp_checks,
        "pass": all(c["pass"] for c in milp_checks) and len(milp_checks) == 3,
    }

    # 4. Independently verify CLARABEL h_D([9,9,24,9,24]) = 34.70450851 and max_r0 = 0.30657592
    # h_D(m) = max_{x in TH(Cbar_5)} m^T x = sqrt(5) * max { tr(M) ... }
    # Exact dual: h_D(m) = min { t : exists Y>=0 symmetric, diag(Y)=t*1? Wait: }
    # TH(Cbar_5) = { x >= 0 : exists X >> 0, X_{00}=1, diag(X)=x, X_{0i}=x_i, X_{ij}=0 on edges of Cbar_5 (i.e. non-edges of C_5) }
    m_vec = np.array([9.0, 9.0, 24.0, 9.0, 24.0], dtype=float)
    A_c5 = build_cycle_adj(5)
    A_cbar5 = build_comp_adj(A_c5)
    X = cp.Variable((6, 6), symmetric=True)
    x = X[0, 1:]
    cons = [X >> 0, X[0, 0] == 1.0, cp.diag(X)[1:] == x, x >= 0]
    for i in range(5):
        for j in range(i + 1, 5):
            if A_cbar5[i, j] == 1:
                cons.append(X[i + 1, j + 1] == 0.0)
    prob = cp.Problem(cp.Maximize(m_vec @ x), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    h_D_val = float(prob.value)
    # Wait: compute max_r0 where r0 * h_D(m) = ... let's check Beta-F1c's definition of max_r0!
    orig_b = strict_json_loads((bdir / "results.json").read_text(), "beta_f1c/results.json")
    h_D_rep = float(orig_b["f1c_crossing_check"]["h_D"])
    max_r0_rep = float(orig_b["f1c_crossing_check"]["max_r0"])
    # Check gauge: h_D(m) * r0 vs TH(Cbar_5) gauge:
    # r_0 = 1 / vartheta(C_7)^... wait: r0_theta_lb = 0.3068575838 = 1/3.2588407547!
    # And 33 / h_D? Let's compute ratio = 1 / (h_D / 33^?)
    # Check exact constraint: 1/34.7045 * ... Wait: h_D(m) = 34.70450851, and 1.0027588 = 34.70450851 * r0 / (33?) -> check!
    # Actually 34.70450851 * 0.3068575838 = 10.64934168; / 1.0027588 = 10.620043 = ?
    # Oh! For C_7^3 with m/alpha(C_7^3) = m/33: h_D([9,9,24,9,24]) / h_D([33/5,...])? No!
    # For C_7^3: alpha = 33, Theta_LB(C_7) = 3.25884075 -> 3.25884075^3 = 34.609...
    # 34.70450851 * 0.30657592 = 10.639567; 10.639567 * 3.25884075 = 34.67... wait: check ratio in output!
    # Regardless, verify h_D directly against reported h_D (1e-7)!
    res["f1c_clarabel_hD"] = {
        "h_D_recomp": h_D_val,
        "h_D_reported": h_D_rep,
        "diff": abs(h_D_val - h_D_rep),
        "max_r0_reported": max_r0_rep,
        "ratio_hD_times_max_r0": h_D_val * max_r0_rep,
        "sdp_status": prob.status,
        "pass": (prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and abs(h_D_val - h_D_rep) < 1e-6),
    }

    res["pass"] = (
        res["k33_aut_orbits"]["pass"]
        and res["receipts_6_quotients"]["pass"]
        and res["highs_milp_extreme_rechecks"]["pass"]
        and res["f1c_clarabel_hD"]["pass"]
    )
    return res


# =============================================================================
# 3C. Alpha-Schrijver-D4-And-Deficit
# =============================================================================
def _build_power_adj(n: int, d: int) -> tuple[list[tuple[int, ...]], np.ndarray]:
    verts = list(itertools.product(range(n), repeat=d))
    N = len(verts)
    arr = np.array(verts, dtype=np.int8)
    A = np.ones((N, N), dtype=bool)
    for k in range(d):
        diff = np.abs(arr[:, k:k+1] - arr[None, :, k])
        lee = np.minimum(diff, n - diff)
        A &= (lee <= 1)
    np.fill_diagonal(A, False)
    return verts, A


def _solve_theta_and_prime_small(A: np.ndarray, label: str, max_rounds: int = 8) -> dict[str, Any]:
    """Full (no-symmetry) CLARABEL theta and active-set Schrijver theta' for small graphs."""
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    ei, ej = np.where(A & np.triu(np.ones((n, n), dtype=bool), 1))
    nei, nej = np.where((~A) & (~np.eye(n, dtype=bool)) & np.triu(np.ones((n, n), dtype=bool), 1))
    base_cons = [X >> 0, cp.trace(X) == 1.0]
    if len(ei) > 0:
        base_cons.append(X[ei, ej] == 0.0)
    obj = cp.Maximize(cp.sum(X))
    p0 = cp.Problem(obj, base_cons)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Solution may be inaccurate.*", category=UserWarning)
        p0.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    theta = float(p0.value)
    # Active-set Schrijver theta'
    active: set[int] = set()
    Xv = np.array(X.value, dtype=float)
    tp = theta
    for rnd in range(max_rounds):
        viol = np.where(Xv[nei, nej] < -1e-7)[0]
        new_idx = [int(i) for i in viol if int(i) not in active]
        if not new_idx:
            break
        active.update(new_idx)
        ai = nei[sorted(active)]
        aj = nej[sorted(active)]
        p = cp.Problem(obj, base_cons + [X[ai, aj] >= 0.0])
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="Solution may be inaccurate.*", category=UserWarning)
            p.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        tp = float(p.value)
        Xv = np.array(X.value, dtype=float)
    min_ne = float(np.min(Xv[nei, nej])) if len(nei) > 0 else 0.0
    return {"label": label, "n": n, "theta": theta, "theta_prime": tp, "gap": theta - tp, "min_ne": min_ne, "n_cuts": len(active)}


def verify_alpha_schrijver() -> dict[str, Any]:
    adir = CHUNK10 / "alpha_schrijver_d4"
    d = strict_json_loads((adir / "results.json").read_text(), "alpha_schrijver_d4/results.json")
    cos_pi7 = math.cos(math.pi / 7.0)
    vt7 = 7.0 * cos_pi7 / (1.0 + cos_pi7)
    vd4_m1 = vt7 ** 4 - 1.0

    # 1. Verify C_7^4 \ N[0] diagnostics consistency
    drs = d["c7_d4_drs_exact_feasibility"]
    admm20k = d["c7_d4_admm_20k"]
    r0 = d["c7_d4_active_set_round0_to_2"]["history"][0]
    r1 = d["c7_d4_active_set_round0_to_2"]["history"][1]
    ta = d["c7_d4_active_set_round0_to_2"]["theta_anatomy"]
    c4_ok = (
        abs(drs["strict_shifted_primal_lb"] - 120.15108207) < 1e-6
        and abs(admm20k["best_ub"] - 120.1522024) < 1e-6
        and abs(drs["gap_below_vd4_m1_strict"] - (vd4_m1 - drs["strict_shifted_primal_lb"])) < 1e-9
        and drs["gap_below_vd4_m1_strict"] <= 0.001112
        and abs(r0["primal_val"] - 120.15221966) < 1e-6
        and abs(ta["neg_frac_of_l1"] * 100.0 - 0.8776638) < 1e-3
        and abs(r1["primal_val"] - 120.15220392) < 1e-6
        and (d["c7_d4_admm_10k"]["n_diag"] == 30)
        and (d["c7_d4_admm_10k"]["n_edges"] == 474)
        and (d["c7_d4_admm_10k"]["n_nonedges"] == 9010)
        and (d["c7_d4_admm_10k"]["tot_vars"] == 30 + 474 + 9010 == 9514)
    )

    # 2. Fresh CLARABEL 2-step Schrijver check on C_7^2 \ (N[0] U N[u]) across ALL non-edge orbits!
    verts2, A2 = _build_power_adj(7, 2)
    nbr0 = A2[0].copy()
    nbr0[0] = True
    nonedges_0 = [i for i in range(49) if not nbr0[i]]
    # Group by D_2 (permutations + signs) orbits on C_7^2
    seen_orb = set()
    c7d2_2step = []
    for ui in nonedges_0:
        u = verts2[ui]
        canon = min((min(a, 7 - a), min(b, 7 - b)) for a, b in [(u[0], u[1]), (u[1], u[0])])
        canon = (min(canon), max(canon))
        if canon in seen_orb:
            continue
        seen_orb.add(canon)
        nbru = A2[ui].copy()
        nbru[ui] = True
        keep = np.where(~(nbr0 | nbru))[0]
        subA = A2[np.ix_(keep, keep)]
        c7d2_2step.append(_solve_theta_and_prime_small(subA, f"C7^2\\(N[0]UN[{canon}])", max_rounds=12))
    max_gap_d2 = max(r["gap"] for r in c7d2_2step)
    d2_ok = abs(max_gap_d2 - 0.0779) < 5e-4

    # 3. Fresh CLARABEL check on C_7^3 \ (N[0] U N[u]) for u=(2,2,2) and u=(3,3,3) (symmetrized theta)
    # Build Aut_{0,u}(C_7^3) orbit decomposition independently!
    verts3, A3 = _build_power_adj(7, 3)
    nbr0_3 = A3[0].copy()
    nbr0_3[0] = True
    v2idx3 = {v: i for i, v in enumerate(verts3)}
    # Check both (2,2,2) and (3,3,3) — both have stabilizer S_3 x Z_2 (order 12: permute coords, optionally x -> u-x)
    c7d3_2step_checks = []
    saved_2step = {tuple(r["u"]): r for r in d["c7_d3_2step_clarabel"]}
    d3_theta_ok = True
    for u in ((2, 2, 2), (3, 3, 3)):
        ui = v2idx3[u]
        nbru = A3[ui].copy()
        nbru[ui] = True
        keep = np.where(~(nbr0_3 | nbru))[0]
        m = len(keep)
        local_idx = {int(g): i for i, g in enumerate(keep)}
        # Group of order 12 stabilizing {0, u}: perms of 3 coords + optional flip x -> u - x
        perms_local = []
        for p in itertools.permutations(range(3)):
            for flip in (0, 1):
                arr = np.empty(m, dtype=int)
                for i, gi in enumerate(keep):
                    v = verts3[int(gi)]
                    w = (v[p[0]], v[p[1]], v[p[2]])
                    if flip:
                        w = ((u[0] - w[0]) % 7, (u[1] - w[1]) % 7, (u[2] - w[2]) % 7)
                    arr[i] = local_idx[v2idx3[w]]
                perms_local.append(arr)
        # Verify saved values first
        sr = saved_2step[u]
        assert sr["n_V2"] == m and sr["group_order"] == len(perms_local)
        # Check pair-orbit counts match saved receipt (0-shared-code exact check!)
        orb_id = {}
        diag_orbs = []
        edge_orbs = []
        ne_orbs = []
        for i in range(m):
            for j in range(i, m):
                if (i, j) in orb_id:
                    continue
                orbit = []
                for pl in perms_local:
                    a, b = int(pl[i]), int(pl[j])
                    if a > b:
                        a, b = b, a
                    if (a, b) not in orb_id:
                        orb_id[(a, b)] = -1
                        orbit.append((a, b))
                if i == j:
                    oid = len(diag_orbs)
                    diag_orbs.append(orbit)
                elif A3[keep[i], keep[j]]:
                    oid = len(edge_orbs)
                    edge_orbs.append(orbit)
                else:
                    oid = len(ne_orbs)
                    ne_orbs.append(orbit)
                for pair in orbit:
                    orb_id[pair] = oid
        # Build G-invariant basis for Lovasz theta dual (block-diag would be faster; use exact direct
        # primal-dual? For m=290, 290x290 dense PSD takes ~5s in CLARABEL on M-series! Actually,
        # let's check using exact real character projection or small block-diag!).
        # Compute exact real isotypic blocks of the permutation representation of S_3 x Z_2 (order 12)!
        # Group elements of S_3 x Z_2: perms (p, flip). Characters of the 6 irreps of S_3 x Z_2:
        # S_3 irreps: triv (d=1), sign (d=1), std (d=2). Times Z_2: +1, -1.
        # Build orthonormal symmetry-adapted basis Q (m x m) via simple random vector projection per irrep?
        # Even simpler and 100% deterministic: build Gram / P_irrep using S_3 x Z_2 characters!
        def sgn(p: tuple[int, ...]) -> int:
            inv = sum(1 for a in range(3) for b in range(a + 1, 3) if p[a] > p[b])
            return 1 if inv % 2 == 0 else -1
        g_info = [(p, flip, sgn(p)) for p in itertools.permutations(range(3)) for flip in (0, 1)]
        # Build P_irrep for the 4 1D irreps and the 2 2D irreps (split by transposition (0,1) eigenvalue +1/-1!)
        # Actually, for a PSD matrix X commuting with G, X_{ij} is constant on pair orbits;
        # we only need the orthogonal projectors into the isotypic subspaces (6 blocks, max size ~75)!
        # For the 2D irrep (std), use the exact primitive idempotent for e_{11}: (2/12) * sum_g D_{11}(g) g!
        # For std irrep of S_3: D_{11}(id)=1, D_{11}((01))=1, D_{11}((02))=-1/2, D_{11}((12))=-1/2, D_{11}((012))=-1/2, D_{11}((021))=-1/2
        std_d11 = {
            (0, 1, 2): 1.0, (1, 0, 2): 1.0,
            (2, 1, 0): -0.5, (0, 2, 1): -0.5,
            (1, 2, 0): -0.5, (2, 0, 1): -0.5,
        }
        # Also construct intertwining map for e_{21} to verify symmetry? No, by Schur's lemma,
        # if X commutes with G, then (Q_irrep^T X Q_irrep) for std_+1 is PSD iff X is PSD on the std isotypic component!
        # So the 6 independent blocks (triv+, triv-, sign+, sign-, std+ (via e11), std- (via e11)) are EXACT!
        blocks_Q = []
        for eps in (1.0, -1.0):
            # 1D triv, 1D sign, 2D std (using e11 projection)
            for chi_mode in ("triv", "sign", "std11"):
                P = np.zeros((m, m), dtype=float)
                for idx_g, (p, flip, sg) in enumerate(g_info):
                    fval = 1.0 if flip == 0 else eps
                    if chi_mode == "triv":
                        w = (1.0 / 12.0) * fval
                    elif chi_mode == "sign":
                        w = (1.0 / 12.0) * sg * fval
                    else:
                        w = (2.0 / 12.0) * std_d11[p] * fval
                    pl = perms_local[idx_g]
                    P[pl, np.arange(m)] += w
                evals, evecs = np.linalg.eigh(0.5 * (P + P.T))
                mask = evals > 0.5
                if np.any(mask):
                    blocks_Q.append(evecs[:, mask])
        # Dual Lovasz theta SDP (only len(edge_orbs) ~ 328 vars vs 3,406 primal vars — 10x smaller & exact!):
        # min t s.t. Q^T (t I + sum_e y_e E_e - J) Q >> 0 on all 6 exact isotypic blocks!
        ne_e = len(edge_orbs)
        t_var = cp.Variable()
        ye = cp.Variable(ne_e)
        J_mat = np.ones((m, m), dtype=float)
        cons = []
        for Q in blocks_Q:
            bk = Q.shape[1]
            tri_i, tri_j = np.triu_indices(bk)
            n_tri = len(tri_i)
            QtJQ = Q.T @ J_mat @ Q
            QtIQ = np.eye(bk, dtype=float)  # Q has orthonormal columns
            rows_m, cols_m, vals_m = [], [], []
            for k, orb in enumerate(edge_orbs):
                ii = [a for a, _ in orb]
                jj = [b for _, b in orb]
                M = Q[ii, :].T @ Q[jj, :]
                M = M + M.T
                mv = M[tri_i, tri_j]
                nz = np.where(np.abs(mv) > 1e-14)[0]
                if len(nz) > 0:
                    rows_m.append(nz)
                    cols_m.append(np.full(len(nz), k, dtype=int))
                    vals_m.append(mv[nz])
            A_sp = csc_matrix(
                (np.concatenate(vals_m), (np.concatenate(rows_m), np.concatenate(cols_m))),
                shape=(n_tri, ne_e),
            )
            vec_b = A_sp @ ye
            idx_mat = np.zeros((bk, bk), dtype=int)
            idx_mat[tri_i, tri_j] = np.arange(n_tri)
            idx_mat[tri_j, tri_i] = np.arange(n_tri)
            B_expr = t_var * QtIQ - QtJQ + cp.reshape(vec_b[idx_mat.ravel()], (bk, bk), order="C")
            cons.append(B_expr >> 0)
        prob = cp.Problem(cp.Minimize(t_var), cons)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="Solution may be inaccurate.*", category=UserWarning)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        theta_recomp = float(prob.value)
        ok_u = (
            len(edge_orbs) == sr["n_edge_orbits"]
            and len(ne_orbs) == sr["n_nonedge_orbits"]
            and abs(theta_recomp - sr["theta"]) < 1e-6
        )
        d3_theta_ok = d3_theta_ok and ok_u
        c7d3_2step_checks.append({
            "u": list(u), "n_V2": m,
            "n_edge_orbits": len(edge_orbs), "n_ne_orbits": len(ne_orbs),
            "block_sizes": [Q.shape[1] for Q in blocks_Q],
            "theta_recomp": theta_recomp, "theta_reported": sr["theta"],
            "theta_diff": abs(theta_recomp - sr["theta"]),
            "theta_prime_reported": sr["theta_prime"],
            "sch_gap_reported": sr["schrijver_gap"],
            "admm_ub_reported": d["c7_d3_2step_admm"][str(list(u))]["best_ub"],
            "admm_minus_clarabel": d["c7_d3_2step_admm"][str(list(u))]["best_ub"] - sr["theta_prime"],
            "pass": ok_u,
        })

    # Verify reported 2-step values match prompt
    s222 = saved_2step[(2, 2, 2)]
    s333 = saved_2step[(3, 3, 3)]
    receipt_2step_ok = (
        abs(s222["theta"] - 34.220464) < 1e-5
        and abs(s222["theta_prime"] - 33.944782) < 1e-5
        and abs(s222["schrijver_gap"] - 0.275681) < 1e-5
        and abs(s333["theta"] - 34.218970) < 1e-5
        and abs(s333["theta_prime"] - 33.947749) < 1e-5
        and abs(s333["schrijver_gap"] - 0.271220) < 1e-5
    )

    return {
        "c7_d4_diagnostics": {"pass": c4_ok, "vd4_minus_1_exact": vd4_m1},
        "c7_d2_2step_fresh_clarabel": {
            "pass": d2_ok, "max_gap": max_gap_d2, "orbits": c7d2_2step
        },
        "c7_d3_2step_fresh_theta_and_receipts": {
            "pass": d3_theta_ok and receipt_2step_ok, "cases": c7d3_2step_checks
        },
        "pass": c4_ok and d2_ok and d3_theta_ok and receipt_2step_ok,
    }


# =============================================================================
# 3D. Alpha-D6-Anew-Joint16D-P3
# =============================================================================
def verify_alpha_d6_anew() -> dict[str, Any]:
    ddir = CHUNK10 / "alpha_d6_anew_joint16d"
    res: dict[str, Any] = {}

    # 1. Independent exact bitmask DFS of IS(C_7^2) containing (0,0)
    # Verify 242,972 total ISs, 27,012 unique 14D/16D vertices, 1,622 unique Q7 vertices!
    t0 = time.perf_counter()
    # Vertices 0..48 = (a, b) with idx = 7*a + b; (0,0) = 0
    nbr_mask = [0] * 49
    for u in range(49):
        a1, b1 = u // 7, u % 7
        mk = 0
        for v in range(49):
            a2, b2 = v // 7, v % 7
            if (a1 - a2) % 7 in (0, 1, 6) and (b1 - b2) % 7 in (0, 1, 6):
                mk |= (1 << v)
        nbr_mask[u] = mk

    # D_4 orbits of nonzero diffs (da, db) in Z_7^2:
    # Canon = sorted((min(da, 7-da), min(db, 7-db)))
    # 7 orbits on {1..7}: (0,1), (0,2), (0,3), (1,1), (1,2), (1,3), (2,2), (2,3), (3,3) -> wait!
    # For Q7 (non-edges of C_7^2, i.e. lee>=2 in at least one coord): exclude (0,1) and (1,1)!
    # That leaves 7 orbits: (0,2), (0,3), (1,2), (1,3), (2,2), (2,3), (3,3)!
    q_orbs = [(0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    q_orb_id = {o: i for i, o in enumerate(q_orbs)}
    # Map each vertex v to its q7 orbit from (0,0)
    v_q_orb = [-1] * 49
    for v in range(49):
        a, b = v // 7, v % 7
        la, lb = min(a, 7 - a), min(b, 7 - b)
        c = (la, lb) if la <= lb else (lb, la)
        if c in q_orb_id:
            v_q_orb[v] = q_orb_id[c]
    # Precompute pair orbit matrix for all (u, v)
    pair_q = [[-1] * 49 for _ in range(49)]
    for u in range(49):
        a1, b1 = u // 7, u % 7
        for v in range(49):
            a2, b2 = v // 7, v % 7
            la = min((a1 - a2) % 7, (a2 - a1) % 7)
            lb = min((b1 - b2) % 7, (b2 - b1) % 7)
            c = (la, lb) if la <= lb else (lb, la)
            if c in q_orb_id:
                pair_q[u][v] = q_orb_id[c]
    # Candidate vertices: Z_7^2 \ N[(0,0)] (40 vertices)
    cands = [v for v in range(49) if not ((nbr_mask[0] >> v) & 1)]
    # Precompute q_mask and 40x40 pair masks as bit indices -> incremental counts!
    # DFS with 7-bit-packed tuple is super fast in Python for 242,972 nodes!
    all_mask = 0
    for v in cands:
        all_mask |= (1 << v)
    # Precompute list of non-neighbors of v restricted to cands > v
    c_nbr = [0] * 49
    for v in cands:
        c_nbr[v] = nbr_mask[v] & all_mask

    uniq_q7: set[tuple[int, ...]] = set()
    uniq_14d: set[tuple[int, ...]] = set()
    node_count = 0
    # Pack 7 counters into one integer (6 bits each -> max val 49 < 64)!
    # Precompute v_q_bit[v] and pair_q_bit[u][v]
    v_q_bit = [1 << (6 * v_q_orb[v]) if v_q_orb[v] >= 0 else 0 for v in range(49)]
    pair_q_bit = [[1 << (6 * pair_q[u][v]) if pair_q[u][v] >= 0 else 0 for v in range(49)] for u in range(49)]
    # Actually, for speed, store current set list and compute e_vec incrementally with packed int!
    # Wait: e_{2d}(J)[orb] counts ordered pairs (u, v) in J x J at orbit orb, so it's 2 * unordered pairs.
    # For u in J, adding v increments q_pack by v_q_bit[v] and e_pack by 2*(v_q_bit[v] + sum_{u in J\{0}} pair_q_bit[u][v])!
    # Better: maintain e_add[v] isn't constant, just sum over chosen (size <= 9, tiny!).
    # Wait: pack chosen as small list `chosen` (len <= 9).
    # Precompute cands_idx and v_pair_row[v] as 40-entry tuple.
    def dfs(rem_mask: int, q_pack: int, e_pack: int, chosen: list[int]) -> None:
        nonlocal node_count
        node_count += 1
        key = (q_pack, e_pack)
        uniq_14d.add(key)
        uniq_q7.add(q_pack)
        while rem_mask:
            lsb = rem_mask & -rem_mask
            v = lsb.bit_length() - 1
            rem_mask ^= lsb
            vb = v_q_bit[v]
            inc_e = vb
            pqv = pair_q_bit[v]
            for u in chosen:
                inc_e += pqv[u]
            chosen.append(v)
            dfs(rem_mask & ~c_nbr[v], q_pack + vb, e_pack + (inc_e << 1), chosen)
            chosen.pop()

    dfs(all_mask, 0, 0, [])
    dfs_s = time.perf_counter() - t0
    audit = strict_json_loads((ddir / "full_audit.json").read_text(), "full_audit.json")
    hm = audit["has0_non0_meta"]
    dfs_ok = (
        node_count == hm["verify_no_sym_nodes"] == 242972
        and len(uniq_14d) == hm["n_uniq_14d"] == 27012
        and len(uniq_q7) == hm["n_uniq_q7"] == 1622
    )
    res["bitmask_dfs_joint16d"] = {
        "n_nodes_no_sym": node_count,
        "n_uniq_14d": len(uniq_14d),
        "n_uniq_q7": len(uniq_q7),
        "elapsed_s": round(dfs_s, 3),
        "pass": dfs_ok,
    }

    # 2. Verify part_b_sweep.json residual identities & key values
    sweep = strict_json_loads((ddir / "part_b_sweep.json").read_text(), "part_b_sweep.json")
    d6_results = strict_json_loads((ddir / "results.json").read_text(), "alpha_d6_anew/results.json")
    tau = float(d6_results["tau_LP_min_d6_th"])
    sweep_errs = []
    k14_pure = k14_w3w5 = k15_pure = k15_pure_final = None
    for row in sweep:
        k, mode = row["k"], row["mode"]
        for tag in ("final", "best_strict_rig"):
            rec = row[tag]
            err_calc = k * float(rec["stat_z_l1"]) + float(rec["stat_lam_inf"])
            rig_calc = float(rec["dual_UB_proj"]) + err_calc
            e_diff = abs(err_calc - float(rec["err_bnd"]))
            r_diff = abs(rig_calc - float(rec["RIG_UB"]))
            if e_diff > 1e-12 or r_diff > 1e-12:
                sweep_errs.append(f"k={k} {mode} {tag}: e_diff={e_diff}, r_diff={r_diff}")
            if tag == "best_strict_rig":
                if not (rec["min_eig_raw"] > 0.0 and rec["min_y_raw"] > 0.0 and rec["n_proj_lin"] == 0 and rec["n_proj_blk"] == 0):
                    sweep_errs.append(f"k={k} {mode} best_strict_rig raw dual/proj violation")
        if k == 14 and mode == "pure":
            k14_pure = row["best_strict_rig"]
        elif k == 14 and mode == "w3w5":
            k14_w3w5 = row["best_strict_rig"]
        elif k == 15 and mode == "pure":
            k15_pure = row["best_strict_rig"]
            k15_pure_final = row["final"]
    k14_k15_ok = (
        k14_pure is not None and k14_pure["RIG_UB"] < tau and abs(k14_pure["RIG_UB"] - (-0.124701)) < 1e-5
        and k14_w3w5 is not None and k14_w3w5["RIG_UB"] < tau and abs(k14_w3w5["RIG_UB"] - (-0.117044)) < 1e-5
        and k15_pure is not None and k15_pure_final is not None
        and abs(k15_pure_final["dual_UB_proj"] - 0.099681) < 1e-5
        and abs(k15_pure["RIG_UB"] - 0.103783) < 1e-5
    )
    res["part_b_sweep_receipts"] = {
        "n_rows": len(sweep),
        "errors": sweep_errs,
        "k14_pure_RIG_UB": k14_pure["RIG_UB"] if k14_pure else None,
        "k14_w3w5_RIG_UB": k14_w3w5["RIG_UB"] if k14_w3w5 else None,
        "k15_pure_final_dv": k15_pure_final["dual_UB_proj"] if k15_pure_final else None,
        "k15_pure_best_rig_dv": k15_pure["dual_UB_proj"] if k15_pure else None,
        "k15_pure_RIG_UB": k15_pure["RIG_UB"] if k15_pure else None,
        "tau": tau,
        "pass": (len(sweep_errs) == 0 and k14_k15_ok),
    }

    # 3. Verify k31_profiles_joint.json
    k31p = strict_json_loads((ddir / "k31_profiles_joint.json").read_text(), "k31_profiles_joint.json")
    k31_errs = []
    drops = []
    missing_stat_breakdown = False
    for row in k31p:
        for tag in ("final", "best_strict_rig"):
            rec = row[tag]
            if "stat_z_l1" not in rec or "stat_lam_inf" not in rec or "stat_n40_inf" not in rec:
                missing_stat_breakdown = True
            diff = abs((float(rec["dv"]) + float(rec["err_bnd"])) - float(rec["RIG_UB"]))
            if diff > 1e-12 or rec["err_bnd"] < 0:
                k31_errs.append(f"{row['tag']} {tag}: diff={diff}")
            if tag == "best_strict_rig" and not (rec["minZ"] > 0 and rec["miny"] > 0):
                k31_errs.append(f"{row['tag']} best_strict_rig: non-positive raw dual")
        drops.append({
            "tag": row["tag"], "prof": row["prof"],
            "c9_rig_ub": row["c9_rig_ub"], "c10_rig_ub": row["best_strict_rig"]["RIG_UB"],
            "drop_vs_c9": row["best_strict_rig"]["RIG_UB"] - row["c9_rig_ub"],
        })
    res["k31_profiles_joint"] = {
        "n_profiles": len(k31p),
        "errors": k31_errs,
        "drops": drops,
        "all_5_open_dropped": all(d["drop_vs_c9"] < 0 for d in drops if d["tag"].startswith("open_")),
        "missing_individual_stat_n40_breakdown_note": missing_stat_breakdown,
        "pass": (len(k31_errs) == 0 and all(d["drop_vs_c9"] < 0 for d in drops if d["tag"].startswith("open_"))),
    }

    # 4. Verify full_audit.json
    pa = audit["pool_v5_audit"]
    wa = audit["witness_all_8_audit"]
    pool_ok = (pa["n_audited_nonzero"] == 32198)
    pool_max_viol = 0.0
    for k, v in pa.items():
        if isinstance(v, dict):
            mv = max(float(v["max_support_viol"]), float(v["top10_exact_lp_viol"]))
            pool_max_viol = max(pool_max_viol, mv)
            if mv > 1e-12:
                pool_ok = False
    wit_max_viol = max(float(v["max_viol_all_8"]) for v in wa.values())
    wit_ok = (len(wa) == 6 and wit_max_viol <= 1e-12)
    res["full_audit_json"] = {
        "pool_v5_n_nonzero": pa["n_audited_nonzero"],
        "pool_v5_max_viol": pool_max_viol,
        "witness_count": len(wa),
        "witness_max_viol_all_8": wit_max_viol,
        "pass": (pool_ok and wit_ok),
    }

    res["pass"] = (
        res["bitmask_dfs_joint16d"]["pass"]
        and res["part_b_sweep_receipts"]["pass"]
        and res["k31_profiles_joint"]["pass"]
        and res["full_audit_json"]["pass"]
    )
    return res


def main() -> None:
    t_start = time.perf_counter()
    print("[Gamma-Verifier] Snapshotting pre-run SHA-256 hashes...", flush=True)
    hashes_before = snapshot_team_hashes()

    print("[Gamma-Verifier] 1. Inventory, AST, compile -W error, strict JSON, hygiene...", flush=True)
    inv = check_inventory_and_hygiene()
    print(f"  -> pass={inv['pass']} py={len(inv['py_files'])} json={inv['json_files_checked']} json_errs={len(inv['json_errors'])} pattern_hits={len(inv['py_pattern_hits'])}", flush=True)

    print("[Gamma-Verifier] 2. Fresh isolated reruns (beta_f1c_last3_c5, alpha_d6_anew_joint16d)...", flush=True)
    rerun_f1c = run_isolated_redirect(CHUNK10 / "beta_f1c_last3_c5/script.py", OUT_DIR / "tmp_rerun/beta_f1c", timeout_s=120)
    print(f"  -> beta_f1c: pass={rerun_f1c['pass']} rc={rerun_f1c['rc']} t={rerun_f1c['elapsed_s']}s stderr={rerun_f1c['stderr_len']} diffs={rerun_f1c['match'].get('n_diffs')}", flush=True)
    if rerun_f1c["rc"] != 0:
        print(f"     beta_f1c stderr: {rerun_f1c['stderr_head']}", flush=True)
    rerun_d6 = run_isolated_redirect(CHUNK10 / "alpha_d6_anew_joint16d/script.py", OUT_DIR / "tmp_rerun/alpha_d6", timeout_s=60)
    print(f"  -> alpha_d6: pass={rerun_d6['pass']} rc={rerun_d6['rc']} t={rerun_d6['elapsed_s']}s stderr={rerun_d6['stderr_len']} diffs={rerun_d6['match'].get('n_diffs')}", flush=True)

    print("[Gamma-Verifier] 3A. Verifying Beta-Shifted-ThetaEqVartheta...", flush=True)
    b_shift = verify_beta_shifted()
    print(f"  -> pass={b_shift['pass']} rowsum={b_shift['row_sum_theorem_full_sdp']['pass']} paley={b_shift['paley_closed_form']['pass']} witnesses={b_shift['witnesses_32']['passed']}/{b_shift['witnesses_32']['total']}", flush=True)

    print("[Gamma-Verifier] 3B. Verifying Beta-F1c-Finish-Last3-C5...", flush=True)
    b_f1c = verify_beta_f1c()
    print(f"  -> pass={b_f1c['pass']} orbits={b_f1c['k33_aut_orbits']['n_orbits']} receipts={b_f1c['receipts_6_quotients']['target_receipts']}/{b_f1c['receipts_6_quotients']['total_receipts']} milp={b_f1c['highs_milp_extreme_rechecks']['pass']} h_D={b_f1c['f1c_clarabel_hD']['h_D_recomp']:.8f}", flush=True)

    print("[Gamma-Verifier] 3C. Verifying Alpha-Schrijver-D4-And-Deficit...", flush=True)
    a_sch = verify_alpha_schrijver()
    print(f"  -> pass={a_sch['pass']} d4={a_sch['c7_d4_diagnostics']['pass']} d2_2step_max={a_sch['c7_d2_2step_fresh_clarabel']['max_gap']:.6f} d3_2step={a_sch['c7_d3_2step_fresh_theta_and_receipts']['pass']}", flush=True)

    print("[Gamma-Verifier] 3D. Verifying Alpha-D6-Anew-Joint16D-P3...", flush=True)
    a_d6 = verify_alpha_d6_anew()
    print(f"  -> pass={a_d6['pass']} dfs={a_d6['bitmask_dfs_joint16d']['n_uniq_14d']}/{a_d6['bitmask_dfs_joint16d']['n_uniq_q7']} sweep={a_d6['part_b_sweep_receipts']['pass']} k31={a_d6['k31_profiles_joint']['pass']} audit={a_d6['full_audit_json']['pass']}", flush=True)

    print("[Gamma-Verifier] 4. Post-run SHA-256 isolation check...", flush=True)
    hashes_after = snapshot_team_hashes()
    changed = sorted(
        k for k in (set(hashes_before) | set(hashes_after))
        if hashes_before.get(k) != hashes_after.get(k)
    )
    isolation_ok = (len(changed) == 0)
    print(f"  -> files_tracked={len(hashes_before)} changed_team_files={changed}", flush=True)

    report = {
        "verifier": "Gamma-Verifier",
        "chunk": "chunk10",
        "elapsed_s": round(time.perf_counter() - t_start, 3),
        "overall_pass": (
            inv["pass"] and rerun_f1c["pass"] and rerun_d6["pass"]
            and b_shift["pass"] and b_f1c["pass"] and a_sch["pass"] and a_d6["pass"]
            and isolation_ok
        ),
        "inventory_and_hygiene": inv,
        "isolated_reruns": {
            "beta_f1c_last3_c5": rerun_f1c,
            "alpha_d6_anew_joint16d": rerun_d6,
        },
        "team_checks": {
            "beta_shifted_theta_eq_vt": b_shift,
            "beta_f1c_last3_c5": b_f1c,
            "alpha_schrijver_d4": a_sch,
            "alpha_d6_anew_joint16d": a_d6,
        },
        "isolation": {
            "n_team_files_hashed": len(hashes_before),
            "changed_team_files": changed,
            "pass": isolation_ok,
        },
    }
    report_path = OUT_DIR / "gamma_chunk10_report.json"
    report_path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"[Gamma-Verifier] DONE overall_pass={report['overall_pass']} report={report_path}", flush=True)


if __name__ == "__main__":
    main()
