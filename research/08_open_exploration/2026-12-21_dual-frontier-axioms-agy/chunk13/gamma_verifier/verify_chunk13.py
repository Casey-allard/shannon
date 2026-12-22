#!/usr/bin/env python3
"""Strictly independent, zero-shared-code adversarial verifier for Chunk 13.

Audits all 4 Chunk 13 teams under:
  chunk13/{beta_f1c_c72xk1, alpha_schrijver_d5, alpha_d6_anew_4layer, beta_asym_chain}

ZERO imports from any team folder or chunk6..chunk12.
Writes strict RFC 8259 JSON to chunk13/gamma_verifier/gamma_chunk13_report.json.
"""
from __future__ import annotations

import ast
import hashlib
import itertools
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
import warnings
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp, minimize
from scipy.sparse import coo_matrix

try:
    import cvxpy as cp
except ImportError as exc:
    raise RuntimeError("cvxpy is required for independent CLARABEL checks") from exc

GAMMA_DIR = Path(__file__).resolve().parent
CHUNK13_DIR = GAMMA_DIR.parent
AGY_DIR = CHUNK13_DIR.parent
REPO_ROOT = AGY_DIR.parents[2]

TEAMS = (
    "beta_f1c_c72xk1",
    "alpha_schrijver_d5",
    "alpha_d6_anew_4layer",
    "beta_asym_chain",
)

EXPECTED_ALPHA_SCHRIJVER_SHA256 = (
    "4c810e37c8ccda96b6e8e21c7c9b5a61799653568d4fe857cbcb991c2f774bc4"
)
SEED_M33_PATH = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
)
READONLY_K31_PROFILES = (
    AGY_DIR / "chunk8/alpha_d6_anew_k31/k31_profiles.py"
)

VT_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VT_C5 = math.sqrt(5.0)
VT_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
VT_H1 = 9.0 / VT_C9
THETA_LB_C23 = 3.2588407547461085
R0 = 1.0 / THETA_LB_C23
R0_SQ = R0 * R0
R0_INV_2 = 1.0 / R0_SQ
R0_INV_3 = 1.0 / (R0 ** 3)
R0_INV_4 = 1.0 / (R0 ** 4)


def reject_json_const(token: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON constant encountered: {token}")


def load_strict_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh, parse_constant=reject_json_const)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# =============================================================================
# Independent Graph & SDP Helpers
# =============================================================================

def dist_mod(a: int, b: int, n: int) -> int:
    d = abs(a - b)
    return d if d <= n - d else n - d


def cn_closed_adj(x: int, y: int, n: int) -> bool:
    d = (x - y) % n
    return d <= 1 or d == n - 1


def cn_bar_closed_adj(x: int, y: int, n: int) -> bool:
    d = (x - y) % n
    return d == 0 or (2 <= d <= n - 2)


def is_adj_cn_tuple(a: tuple[int, ...], b: tuple[int, ...], n: int) -> bool:
    if a == b:
        return False
    for x, y in zip(a, b):
        if not cn_closed_adj(x, y, n):
            return False
    return True


def adj_cn(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return ((1 - A) - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def disj_union(*graphs: np.ndarray) -> np.ndarray:
    n = sum(g.shape[0] for g in graphs)
    out = np.zeros((n, n), dtype=np.int8)
    off = 0
    for g in graphs:
        m = g.shape[0]
        out[off : off + m, off : off + m] = g
        off += m
    return out


def build_h8_indep() -> np.ndarray:
    # Complement of induced subgraph of Paley(17) on [0,1,3,4,5,8,13,16]
    qr = {(k * k) % 17 for k in range(1, 17)}
    P17 = np.zeros((17, 17), dtype=np.int8)
    for i in range(17):
        for j in range(17):
            if i != j and ((i - j) % 17) in qr:
                P17[i, j] = 1
    S8 = [0, 1, 3, 4, 5, 8, 13, 16]
    return comp_adj(P17[np.ix_(S8, S8)])


def build_p6_indep() -> np.ndarray:
    A = np.zeros((6, 6), dtype=np.int8)
    for i in range(5):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def build_k2_indep() -> np.ndarray:
    return np.array([[0, 1], [1, 0]], dtype=np.int8)


def clarabel_th_support(A_bar: np.ndarray, c: np.ndarray, k1_mode: bool = False) -> dict[str, Any]:
    """Compute h_{TH(G_bar)}(c) = max { c^T x : x in TH(G_bar) } with CLARABEL.
    Here A_bar is the adjacency matrix of G_bar (so Y_ij = 0 on edges of G_bar).
    """
    n = A_bar.shape[0]
    x = cp.Variable(n)
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [np.ones((1, 1)), cp.reshape(x, (1, n), order="C")],
        [cp.reshape(x, (n, 1), order="C"), Y],
    ])
    edges = np.argwhere(np.triu(A_bar, k=1) == 1)
    cons: list[Any] = [M >> 0, cp.diag(Y) == x, x >= 0.0]
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(np.asarray(c, dtype=float) @ x), cons)
    opts = (
        {"tol_gap_abs": 1e-7, "tol_gap_rel": 1e-7, "tol_feas": 1e-7, "max_iter": 250}
        if k1_mode
        else {"tol_gap_abs": 1e-9, "tol_gap_rel": 1e-9, "tol_feas": 1e-9, "max_iter": 250}
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, **opts)
    Yv = np.asarray(Y.value, dtype=float)
    xv = np.asarray(x.value, dtype=float)
    Mv = np.block([[np.ones((1, 1)), xv.reshape(1, n)], [xv.reshape(n, 1), Yv]])
    min_eig = float(np.min(np.linalg.eigvalsh(0.5 * (Mv + Mv.T))))
    max_edge = float(np.max(np.abs(Yv[edges[:, 0], edges[:, 1]]))) if len(edges) else 0.0
    max_diag = float(np.max(np.abs(np.diag(Yv) - xv)))
    return {
        "status": str(prob.status),
        "val": float(prob.value),
        "min_eig": min_eig,
        "max_edge": max_edge,
        "max_diag": max_diag,
    }


def clarabel_hd_cb7(m: list[int], r0: float = R0) -> dict[str, Any]:
    """Compute h_D(m) = max_{y >= 0, sum y = 1/r0, M(y) >> 0} m^T y for D(Cbar_7).
    M(y) is 8x8 with M[0,0]=1, M[0,1:]=y, diag(M[1:,1:])=y, M[i+1,j+1]=0 on edges of C_7.
    """
    assert len(m) == 7
    y = cp.Variable(7)
    Y = cp.Variable((7, 7), symmetric=True)
    M = cp.bmat([
        [np.ones((1, 1)), cp.reshape(y, (1, 7), order="C")],
        [cp.reshape(y, (7, 1), order="C"), Y],
    ])
    cons = [M >> 0, cp.diag(Y) == y, y >= 0.0, cp.sum(y) <= 1.0 / r0]
    for i in range(7):
        j = (i + 1) % 7
        cons.append(Y[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(np.asarray(m, dtype=float) @ y), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=250)
    yv = np.asarray(y.value, dtype=float)
    Yv = np.asarray(Y.value, dtype=float)
    Mv = np.block([[np.ones((1, 1)), yv.reshape(1, 7)], [yv.reshape(7, 1), Yv]])
    min_eig = float(np.min(np.linalg.eigvalsh(0.5 * (Mv + Mv.T))))
    return {
        "status": str(prob.status),
        "val": float(prob.value),
        "min_eig": min_eig,
        "sum_y": float(np.sum(yv)),
        "min_y": float(np.min(yv)),
        "y_star": [float(v) for v in yv],
    }


def exact_alpha_highs(A: np.ndarray) -> dict[str, Any]:
    """Exact independence number via pure-graph HiGHS MILP (zero time limit)."""
    n = A.shape[0]
    rows, cols, data = [], [], []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                rows.extend([r, r])
                cols.extend([i, j])
                data.extend([1.0, 1.0])
                r += 1
    M = coo_matrix((data, (rows, cols)), shape=(r, n)).tocsc()
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(M, -np.inf, np.ones(r)),
    )
    assert res.status == 0, f"HiGHS failed: status={res.status} msg={res.message}"
    sol = np.rint(res.x).astype(int)
    verts = [int(i) for i in range(n) if sol[i] == 1]
    for i in range(len(verts)):
        for j in range(i + 1, len(verts)):
            assert A[verts[i], verts[j]] == 0
    return {"alpha": len(verts), "status": int(res.status), "witness": verts}


# =============================================================================
# 1. Hygiene & Isolation Audit
# =============================================================================

def audit_hygiene() -> dict[str, Any]:
    t0 = time.perf_counter()
    pycache_dirs = []
    pyc_files = []
    icloud_conflicts = []
    blocked_exts = []
    binary_magics = []
    c_leftovers = []
    py_files = []
    json_files = []

    ELF = b"\x7fELF"
    MACHOS = (b"\xcf\xfa\xed\xfe", b"\xfe\xed\xfa\xcf", b"\xce\xfa\xed\xfe", b"\xfe\xed\xfa\xce", b"\xca\xfe\xba\xbe")
    BAD_EXTS = {".npz", ".npy", ".log", ".stdout", ".dylib", ".so", ".o", ".a", ".exe"}
    CONFLICT_RE = re.compile(r" [2-9](?:\.[^/]+)?$")

    for root, dirs, files in os.walk(CHUNK13_DIR):
        root_p = Path(root)
        for d in dirs:
            if d == "__pycache__":
                pycache_dirs.append(str((root_p / d).relative_to(CHUNK13_DIR)))
            if CONFLICT_RE.search(d):
                icloud_conflicts.append(str((root_p / d).relative_to(CHUNK13_DIR)))
        for fn in files:
            p = root_p / fn
            rel = str(p.relative_to(CHUNK13_DIR))
            # Skip our own output report if re-run
            if p.resolve() == (GAMMA_DIR / "gamma_chunk13_report.json").resolve():
                continue
            if fn.endswith(".pyc"):
                pyc_files.append(rel)
            if CONFLICT_RE.search(fn):
                icloud_conflicts.append(rel)
            if p.suffix.lower() in BAD_EXTS:
                blocked_exts.append(rel)
            if p.suffix.lower() == ".c":
                c_leftovers.append(rel)
            if p.suffix == ".py":
                py_files.append(p)
            if p.suffix == ".json":
                json_files.append(p)
            # Magic-byte check on files without text extensions
            if p.suffix.lower() not in {".py", ".json", ".md", ".cpp", ".h", ".hpp", ".txt", ".toml"}:
                with p.open("rb") as fh:
                    hdr = fh.read(4)
                if hdr == ELF or hdr in MACHOS:
                    binary_magics.append(rel)

    # Git status isolation check
    gs = subprocess.run(
        ["git", "status", "--short"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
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
        "research/campaigns.json",
        "ShannonC7/",
        "papers/",
        "RESULTS.md",
        "research/02_discovery_stages/",
        "research/05_exact_theta_stages/",
    )
    protected_violations = []
    unrelated_entries = []
    for line in gs.stdout.splitlines():
        if not line.strip():
            continue
        code = line[:2]
        path_part = line[3:].strip().strip('"')
        # Untracked chunk11 dylibs are pre-existing outside chunk13; still note clearly!
        hit = any(path_part.startswith(pref) or path_part == pref.rstrip("/") for pref in protected_prefixes)
        if hit and code.strip() != "??":
            protected_violations.append(line)
        elif hit and "chunk11/" in path_part and path_part.endswith(".dylib"):
            unrelated_entries.append(f"[pre-existing untracked] {line}")
        elif not path_part.startswith("research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk13/"):
            unrelated_entries.append(line)

    # py_compile to temp dir on every .py under chunk13 (4 teams + gamma_verifier)
    py_compile_errors = []
    with tempfile.TemporaryDirectory() as td:
        for pf in sorted(py_files):
            out_pyc = Path(td) / (str(pf.relative_to(CHUNK13_DIR)).replace(os.sep, "_") + ".pyc")
            proc = subprocess.run(
                [sys.executable, "-B", "-W", "error", "-c",
                 f"import py_compile; py_compile.compile({str(pf)!r}, cfile={str(out_pyc)!r}, doraise=True)"],
                capture_output=True,
                text=True,
            )
            if proc.returncode != 0:
                py_compile_errors.append({"file": str(pf.relative_to(CHUNK13_DIR)), "stderr": proc.stderr.strip()})

    # AST audit across the 4 team directories
    ast_time_limits = []
    ast_allow_nan_true = []
    ast_subprocess_notes = []
    for team in TEAMS:
        for pf in sorted((CHUNK13_DIR / team).rglob("*.py")):
            rel = str(pf.relative_to(CHUNK13_DIR))
            src = pf.read_text(encoding="utf-8")
            tree = ast.parse(src, filename=rel)
            for node in ast.walk(tree):
                if isinstance(node, ast.keyword) and node.arg == "allow_nan":
                    if isinstance(node.value, ast.Constant) and node.value.value is True:
                        ast_allow_nan_true.append({"file": rel, "line": node.lineno})
                if isinstance(node, ast.keyword) and node.arg and "time_limit" in node.arg.lower():
                    ast_time_limits.append({"file": rel, "line": node.lineno, "kind": f"kwarg:{node.arg}"})
                if isinstance(node, ast.Constant) and isinstance(node.value, str) and node.value.lower() == "time_limit":
                    ast_time_limits.append({"file": rel, "line": node.lineno, "kind": "str:time_limit"})
                if isinstance(node, ast.Call):
                    func = node.func
                    if isinstance(func, ast.Attribute) and func.attr in ("run", "Popen", "check_output", "check_call", "CDLL"):
                        if isinstance(func.value, ast.Name) and func.value.id in ("subprocess", "ctypes"):
                            ast_subprocess_notes.append({"file": rel, "line": node.lineno, "call": f"{func.value.id}.{func.attr}"})

    # Strict RFC 8259 JSON parse across ALL .json under chunk13
    json_errors = []
    for jf in sorted(json_files):
        try:
            load_strict_json(jf)
        except Exception as exc:
            json_errors.append({"file": str(jf.relative_to(CHUNK13_DIR)), "error": str(exc)})

    passed = (
        len(pycache_dirs) == 0
        and len(pyc_files) == 0
        and len(icloud_conflicts) == 0
        and len(blocked_exts) == 0
        and len(c_leftovers) == 0
        and len(binary_magics) == 0
        and len(protected_violations) == 0
        and len(py_compile_errors) == 0
        and len(ast_allow_nan_true) == 0
        and len(ast_time_limits) == 0
        and len(json_errors) == 0
    )
    return {
        "pass": passed,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "pycache_dirs": pycache_dirs,
        "pyc_files": pyc_files,
        "icloud_conflicts": icloud_conflicts,
        "blocked_exts": blocked_exts,
        "c_leftovers": c_leftovers,
        "binary_magics": binary_magics,
        "protected_violations": protected_violations,
        "unrelated_git_entries_count": len(unrelated_entries),
        "unrelated_git_entries_sample": unrelated_entries[:15],
        "py_files_compiled": len(py_files),
        "py_compile_errors": py_compile_errors,
        "ast_time_limits": ast_time_limits,
        "ast_allow_nan_true": ast_allow_nan_true,
        "ast_subprocess_ctypes_notes": ast_subprocess_notes,
        "json_files_checked": len(json_files),
        "json_errors": json_errors,
    }


# =============================================================================
# 2. Team beta_f1c_c72xk1 Independent Audit
# =============================================================================

def _enum_c72_10is() -> list[tuple[int, ...]]:
    """Independent row-by-row DP enumeration of all 10-ISs of C_7^2."""
    # Valid independent sets in a single C_7 row (7 bits)
    row_states: list[tuple[int, int]] = []
    for m in range(1 << 7):
        ok = True
        for i in range(7):
            if ((m >> i) & 1) and ((m >> ((i + 1) % 7)) & 1):
                ok = False
                break
        if ok:
            row_states.append((m, m.bit_count()))
    compat: dict[int, list[int]] = {}
    for m1, _ in row_states:
        lst = []
        for m2, _ in row_states:
            if (m1 & m2) == 0 and (m1 & ((m2 << 1) | (m2 >> 6)) & 127) == 0 and (m1 & ((m2 >> 1) | (m2 << 6)) & 127) == 0:
                lst.append(m2)
        compat[m1] = lst

    out: list[tuple[int, ...]] = []
    # For each starting row r0, DP backwards feasibility for remaining rows reaching sum=10
    # Simple recursive with exact upper bound (each remaining row pair sums <= 3? Better: exact DP reachability!)
    # max sum from t remaining rows starting after prev_m ending compatible with r0:
    row_cnt = {m: c for m, c in row_states}
    for r0, c0 in row_states:
        # max_rem[rem_rows][prev]
        dp_max = [{} for _ in range(7)]
        for m, cm in row_states:
            if m in compat[r0]:
                dp_max[1][m] = cm
        for r in range(2, 7):
            cur = {}
            for m, cm in row_states:
                best = -1
                for nxt in compat[m]:
                    v = dp_max[r - 1].get(nxt, -1)
                    if v > best:
                        best = v
                if best >= 0:
                    cur[m] = cm + best
            dp_max[r] = cur

        def rec(step: int, prev: int, chosen: list[int], need: int) -> None:
            rem = 7 - step
            if rem == 0:
                if need == 0 and r0 in compat[prev]:
                    verts = []
                    for x, rm in enumerate(chosen):
                        for y in range(7):
                            if (rm >> y) & 1:
                                verts.append(x * 7 + y)
                    out.append(tuple(verts))
                return
            for nxt in compat[prev]:
                cn = row_cnt[nxt]
                if cn > need:
                    continue
                if rem == 1:
                    if cn == need and r0 in compat[nxt]:
                        chosen.append(nxt)
                        rec(7, nxt, chosen, 0)
                        chosen.pop()
                else:
                    if dp_max[rem].get(nxt, -1) >= need:
                        chosen.append(nxt)
                        rec(step + 1, nxt, chosen, need - cn)
                        chosen.pop()

        rec(1, r0, [r0], 10 - c0)
    return out


def _c72_10is_orbits(sets10: list[tuple[int, ...]]) -> list[tuple[tuple[int, ...], int]]:
    """Compute Aut(C_7^2) = D_7^2 |x Z_2 orbits on the 980 10-ISs."""
    # Precompute vertex mappings for generators: shift x, shift y, flip x, flip y, swap x<->y
    def apply_v(v: int, dx: int, dy: int, sx: int, sy: int, sw: int) -> int:
        x, y = divmod(v, 7)
        x = (sx * x + dx) % 7
        y = (sy * y + dy) % 7
        if sw:
            x, y = y, x
        return x * 7 + y

    # Build orbit reps by BFS using generators (shift_x, shift_y, flip_x, flip_y, swap)
    gens = [
        lambda v: apply_v(v, 1, 0, 1, 1, 0),
        lambda v: apply_v(v, 0, 1, 1, 1, 0),
        lambda v: apply_v(v, 0, 0, -1, 1, 0),
        lambda v: apply_v(v, 0, 0, 1, -1, 0),
        lambda v: apply_v(v, 0, 0, 1, 1, 1),
    ]
    unseen = set(sets10)
    orbs = []
    while unseen:
        start = min(unseen)
        stack = [start]
        orb = {start}
        unseen.remove(start)
        while stack:
            cur = stack.pop()
            for g in gens:
                nxt = tuple(sorted(g(v) for v in cur))
                if nxt not in orb:
                    orb.add(nxt)
                    unseen.discard(nxt)
                    stack.append(nxt)
        orbs.append((start, len(orb)))
    orbs.sort(key=lambda kv: -kv[1])
    return orbs


def _d9_canon(m: tuple[int, ...]) -> tuple[int, ...]:
    n = len(m)
    best = m
    for s in range(n):
        r1 = tuple(m[(i + s) % n] for i in range(n))
        r2 = tuple(m[(s - i) % n] for i in range(n))
        if r1 < best:
            best = r1
        if r2 < best:
            best = r2
    return best


def _enum_c72_h1_profiles_sum22() -> list[tuple[int, ...]]:
    """Independently classify all m in Z_>=0^9 with sum=22 and S_q <= 10 mod D_9."""
    # Since sum m = 22 and sum S_q = 4*22 = 88 <= 90, s_q = 10 - S_q >= 0 has sum s_q = 2!
    # Also m_q - m_{q-1} = S_q - S_{q+2} = s_{q+2} - s_q!
    found = set()
    for i in range(9):
        for j in range(i, 9):
            s = [0] * 9
            s[i] += 1
            s[j] += 1
            # Solve m_q - m_{q-1} = s_{q+2} - s_q with m_0 = 0
            rel = [0] * 9
            for q in range(1, 9):
                rel[q] = rel[q - 1] + (s[(q + 2) % 9] - s[q])
            # Check consistency at q=0: rel[0] - rel[8] == s[2] - s[0]
            assert (rel[0] - rel[8]) == (s[2] - s[0])
            sum_rel = sum(rel)
            if (22 - sum_rel) % 9 != 0:
                continue
            m0 = (22 - sum_rel) // 9
            m = tuple(m0 + r for r in rel)
            if min(m) < 0:
                continue
            assert sum(m) == 22
            for q in range(9):
                sq = m[q] + m[(q + 2) % 9] + m[(q + 4) % 9] + m[(q + 6) % 9]
                assert sq == 10 - s[q] <= 10
            found.add(_d9_canon(m))
    return sorted(found)


def _pattern_check_c72_h1(
    m: tuple[int, ...],
    sets10_masks: list[int],
    orbs_10: list[tuple[tuple[int, ...], int]],
    closed_nb_mask: list[int],
) -> tuple[bool, int, list[int] | None]:
    """Exact 10-IS pattern decomposition proof for C_7^2 ⊠ H_1.
    Returns (found, nodes, witness_verts_or_None).
    """
    S = [m[q] + m[(q + 2) % 9] + m[(q + 4) % 9] + m[(q + 6) % 9] for q in range(9)]
    # Pick q_fixed with S[q_fixed] == 10 and largest max fiber in Q_{q_fixed} for minimal partitions
    best_q = -1
    best_key = (10**9,)
    for q in range(9):
        if S[q] != 10:
            continue
        Q = [(q + 2 * t) % 9 for t in range(4)]
        counts = sorted([m[h] for h in Q], reverse=True)
        nparts = math.factorial(10)
        for c in counts:
            nparts //= math.factorial(c)
        if (nparts,) < best_key:
            best_key = (nparts,)
            best_q = q
    assert best_q >= 0
    Q = [(best_q + 2 * t) % 9 for t in range(4)]
    rem_h = [h for h in range(9) if h not in Q]
    # Order remaining 5 fibers: most constrained first (highest neighbor count among placed)
    h1_adj = [[cn_bar_closed_adj(a, b, 9) and a != b for b in range(9)] for a in range(9)]
    order = list(Q)
    while len(order) < 9:
        nxt = max(rem_h, key=lambda h: (sum(1 for p in order if h1_adj[h][p]), m[h]))
        order.append(nxt)
        rem_h.remove(nxt)
    rem_5 = order[4:]
    # Adjacency lists among the 9 fibers
    placed_adj = [[] for _ in range(5)]
    for idx, h in enumerate(rem_5):
        placed_adj[idx] = [p for p in order[: 4 + idx] if h1_adj[h][p]]

    # Precompute bitmask of vertices in C_7^2 for quick availability
    ALL_49 = (1 << 49) - 1
    nodes = 0
    # Recursive assignment of the 5 remaining fibers using vertices compatible with placed_adj
    # Plus exact Q_q <= 10 check is automatic since fiber sizes are FIXED to m!
    # Also note: vertices within the same fiber h MUST form an independent set in C_7^2!
    # Precompute, for each vertex v, the mask of forbidden vertices in same fiber OR adjacent fiber (closed_nb_mask[v]).
    # Wait: even stronger — for any future fiber h', we track allowed_mask[h'] directly!
    # Actually, since S_q' == 10 for almost all q', we ALSO track the exact union of placed vertices in Q_q'
    # so any subset exceeding 10-IS capacity isn't possible — WAIT: the union of ANY clique Q_q' is an IS of C_7^2!
    # That means vertices in fiber h and fiber h' (when h~h' in H_1) CANNOT share closed neighborhood!
    # That's ALREADY enforced by forbidden_mask = OR_{v in F_p} closed_nb_mask[v] for p adjacent to h!
    # And inside fiber h, selecting k vertices with closed_nb_mask disjoint gives an IS of size k.
    # For blazing speed, precompute per-orbit compat masks and fill the 5 remaining fibers in one DFS!
    Q_adj_to_rem = [[t for t in range(4) if h1_adj[rem_5[i]][Q[t]]] for i in range(5)]
    # Precompute exact cliques of H_1 of size 4 for union-in-sets10 pruning? Actually just DFS with bitmasks!
    rem_adj_prev = [[j for j in range(i) if h1_adj[rem_5[i]][rem_5[j]]] for i in range(5)]
    rem_adj_next = [[j for j in range(i + 1, 5) if h1_adj[rem_5[i]][rem_5[j]]] for i in range(5)]

    # Fast vertex-picking inside one fiber h with exact count k from avail bitmask
    def pick_fiber(k: int, avail: int, chosen_mask: int, out_list: list[int]) -> None:
        if k == 0:
            out_list.append(chosen_mask)
            return
        if avail.bit_count() < k:
            return
        cur = avail
        while cur:
            if cur.bit_count() < k:
                return
            lsb = cur & -cur
            v = lsb.bit_length() - 1
            cur ^= lsb
            pick_fiber(k - 1, cur & ~closed_nb_mask[v], chosen_mask | lsb, out_list)

    # Even faster: recursive partition of the 10-element orbit rep into Q[0..3] with exact counts m[Q[t]]
    sizes_q = [m[h] for h in Q]
    sizes_r = [m[h] for h in rem_5]

    for rep_verts, _ in orbs_10:
        # Partition rep_verts into 4 subsets of sizes sizes_q
        def rec_part(qi: int, rem_v: list[int], q_masks: list[int]) -> list[int] | None:
            nonlocal nodes
            if qi == 3:
                q_masks[3] = 0
                for v in rem_v:
                    q_masks[3] |= 1 << v
                # Compute initial avail bitmask for each of the 5 remaining fibers
                av = [ALL_49] * 5
                for i in range(5):
                    forb = 0
                    for t in Q_adj_to_rem[i]:
                        qm = q_masks[t]
                        while qm:
                            lsb = qm & -qm
                            forb |= closed_nb_mask[lsb.bit_length() - 1]
                            qm ^= lsb
                    av[i] = ALL_49 & ~forb
                    if av[i].bit_count() < sizes_r[i]:
                        return None
                # Also prune: max fiber size in C_7^2 is 10, here sizes_r[i] <= 4
                return fill_rem(0, av, [0] * 5, q_masks)
            sz = sizes_q[qi]
            for comb in itertools.combinations(range(len(rem_v)), sz):
                cset = set(comb)
                mask = 0
                nxt_rem = []
                for idx_v, v in enumerate(rem_v):
                    if idx_v in cset:
                        mask |= 1 << v
                    else:
                        nxt_rem.append(v)
                q_masks[qi] = mask
                ans = rec_part(qi + 1, nxt_rem, q_masks)
                if ans is not None:
                    return ans
            return None

        def fill_rem(ri: int, av: list[int], r_masks: list[int], q_masks: list[int]) -> list[int] | None:
            nonlocal nodes
            nodes += 1
            if ri == 5:
                verts = []
                for t in range(4):
                    mm = q_masks[t]
                    while mm:
                        lsb = mm & -mm
                        verts.append((lsb.bit_length() - 1) * 9 + Q[t])
                        mm ^= lsb
                for i in range(5):
                    mm = r_masks[i]
                    while mm:
                        lsb = mm & -mm
                        verts.append((lsb.bit_length() - 1) * 9 + rem_5[i])
                        mm ^= lsb
                return sorted(verts)
            # Pick most constrained remaining fiber? Fixed order is super clean; dynamic check of count first
            for i in range(ri, 5):
                if av[i].bit_count() < sizes_r[i]:
                    return None
            # Try picking exact IS of size sizes_r[ri] from av[ri]
            cands: list[int] = []
            pick_fiber(sizes_r[ri], av[ri], 0, cands)
            if not cands:
                return None
            for cm in cands:
                r_masks[ri] = cm
                # Propagate to future adjacent fibers
                forb = 0
                mm = cm
                while mm:
                    lsb = mm & -mm
                    forb |= closed_nb_mask[lsb.bit_length() - 1]
                    mm ^= lsb
                ok = True
                new_av = av.copy()
                for j in rem_adj_next[ri]:
                    nv = new_av[j] & ~forb
                    if nv.bit_count() < sizes_r[j]:
                        ok = False
                        break
                    new_av[j] = nv
                if ok:
                    ans = fill_rem(ri + 1, new_av, r_masks, q_masks)
                    if ans is not None:
                        return ans
            return None

        res = rec_part(0, list(rep_verts), [0, 0, 0, 0])
        if res is not None:
            return True, nodes, res
    return False, nodes, None


def _pure_graph_highs_c72_h1(m: tuple[int, ...], fix_h: int) -> dict[str, Any]:
    """Pure-graph HiGHS MILP (zero time limit, zero 10-IS decomposition) for C_7^2 ⊠ H_1 with exact fiber profile m."""
    t0 = time.perf_counter()
    # Fix vertex (0,0) in fiber fix_h (by vertex transitivity of C_7^2!)
    assert m[fix_h] >= 1
    n = 441
    # Build edges of C_7^2 ⊠ H_1
    rows, cols, data = [], [], []
    r = 0
    # Pairwise edges? Too many pairwise constraints; use maximal clique cuts inside C_7^2 x {h} and K_4 cliques of H_1!
    # Wait: even cleaner and super strong:
    #   For each vertex v in C_7^2 and each K_4 clique Q_q in H_1: sum_{h in Q_q} x_{v, h} <= 1 (441 constraints)
    #   Plus for each adjacent pair {h1, h2} in H_1 and each edge {u, v} in C_7^2: x_{u, h1} + x_{v, h2} <= 1
    #   Plus for each h and each edge {u, v} in C_7^2: x_{u, h} + x_{v, h} <= 1
    #   Plus exact K_16 clique cuts: for each (x, y) in C_7^2 and each K_4 Q_q in H_1, the 2x2x4 box {(x+{0,1}) x (y+{0,1}) x Q_q} is a K_16!
    for x in range(7):
        for y in range(7):
            c4 = [((x + dx) % 7) * 7 + ((y + dy) % 7) for dx in (0, 1) for dy in (0, 1)]
            for q in range(9):
                Q4 = [(q + 2 * t) % 9 for t in range(4)]
                for cv in c4:
                    for hv in Q4:
                        rows.append(r)
                        cols.append(cv * 9 + hv)
                        data.append(1.0)
                r += 1
    # Also exact fiber equalities: sum_{v in C_7^2} x_{v, h} == m[h]
    lb = np.full(r + 9 + 1, -np.inf)
    ub = np.ones(r + 9 + 1)
    for h in range(9):
        for cv in range(49):
            rows.append(r)
            cols.append(cv * 9 + h)
            data.append(1.0)
        lb[r] = float(m[h])
        ub[r] = float(m[h])
        r += 1
    # Fix vertex (0,0,fix_h) = 1
    rows.append(r)
    cols.append(0 * 9 + fix_h)
    data.append(1.0)
    lb[r] = 1.0
    ub[r] = 1.0
    r += 1

    # Double-check the K_16 cuts cover EVERY edge of C_7^2 ⊠ H_1!
    # Two distinct vertices (x1,y1,h1) and (x2,y2,h2) are adjacent iff:
    #   dist(x1,x2)<=1 (so both lie in {x,x+1} for some x),
    #   dist(y1,y2)<=1 (so both lie in {y,y+1} for some y),
    #   dist_9(h1,h2) in {0,2,3,4,5,6,7}!
    # WAIT: CHECK if dist_9 = 3 (or 6) lies in some Q_q = {q, q+2, q+4, q+6}!
    #   For q=0, Q_0 = {0, 2, 4, 6} has differences {2, 4, 3 mod 9! (6->0 is 3!)} YES!!
    #   2-0=2, 4-0=4, 6-0=3! So EVERY dist in {2,3,4,5,6,7} IS inside some Q_q!!
    for d in (0, 2, 3, 4, 5, 6, 7):
        covered = any((0 in {(q + 2 * t) % 9 for t in range(4)}) and (d in {(q + 2 * t) % 9 for t in range(4)}) for q in range(9))
        assert covered, f"dist {d} not covered by K_4 cliques Q_q!"

    M = coo_matrix((data, (rows, cols)), shape=(r, n)).tocsc()
    res = milp(
        c=np.zeros(n),
        integrality=np.ones(n),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(M, lb, ub),
    )
    return {
        "m": list(m),
        "fix_h": fix_h,
        "status": int(res.status),
        "message": str(res.message),
        "n_constraints": r,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def _verify_zero_edges_c72_h1(verts: list[int]) -> None:
    assert len(verts) == len(set(verts))
    for i in range(len(verts)):
        u = verts[i]
        assert 0 <= u < 441
        c1, h1 = divmod(u, 9)
        x1, y1 = divmod(c1, 7)
        for j in range(i + 1, len(verts)):
            v = verts[j]
            c2, h2 = divmod(v, 9)
            x2, y2 = divmod(c2, 7)
            assert not (cn_closed_adj(x1, x2, 7) and cn_closed_adj(y1, y2, 7) and cn_bar_closed_adj(h1, h2, 9)), f"Edge {u}-{v}!"


def _verify_zero_edges_c72_c9(verts: list[int]) -> None:
    assert len(verts) == len(set(verts))
    for i in range(len(verts)):
        u = verts[i]
        assert 0 <= u < 441
        c1, b1 = divmod(u, 9)
        x1, y1 = divmod(c1, 7)
        for j in range(i + 1, len(verts)):
            v = verts[j]
            c2, b2 = divmod(v, 9)
            x2, y2 = divmod(c2, 7)
            assert not (cn_closed_adj(x1, x2, 7) and cn_closed_adj(y1, y2, 7) and cn_closed_adj(b1, b2, 9)), f"Edge {u}-{v}!"


def _verify_zero_edges_c72_k1(verts: list[int]) -> None:
    assert len(verts) == len(set(verts))
    for i in range(len(verts)):
        u = verts[i]
        assert 0 <= u < 3969
        c1, k1 = divmod(u, 81)
        x1, y1 = divmod(c1, 7)
        a1, b1 = divmod(k1, 9)
        for j in range(i + 1, len(verts)):
            v = verts[j]
            c2, k2 = divmod(v, 81)
            x2, y2 = divmod(c2, 7)
            a2, b2 = divmod(k2, 9)
            assert not (cn_closed_adj(x1, x2, 7) and cn_closed_adj(y1, y2, 7) and cn_bar_closed_adj(a1, a2, 9) and cn_closed_adj(b1, b2, 9)), f"Edge {u}-{v}!"


def _verify_zero_edges_c73_h1(verts: list[int]) -> None:
    assert len(verts) == len(set(verts))
    for i in range(len(verts)):
        u = verts[i]
        assert 0 <= u < 3087
        c1, h1 = divmod(u, 9)
        x1, rem = divmod(c1, 49)
        y1, z1 = divmod(rem, 7)
        for j in range(i + 1, len(verts)):
            v = verts[j]
            c2, h2 = divmod(v, 9)
            x2, rem2 = divmod(c2, 49)
            y2, z2 = divmod(rem2, 7)
            assert not (cn_closed_adj(x1, x2, 7) and cn_closed_adj(y1, y2, 7) and cn_closed_adj(z1, z2, 7) and cn_bar_closed_adj(h1, h2, 9)), f"Edge {u}-{v}!"


def audit_beta_f1c_c72xk1() -> dict[str, Any]:
    t0 = time.perf_counter()
    team_dir = CHUNK13_DIR / "beta_f1c_c72xk1"
    res_json = load_strict_json(team_dir / "results.json")
    part_json = load_strict_json(team_dir / "exact_c72_h1_partition_out.json")

    # (a) Verify Q_q is a K_4 clique in H_1 = Cbar_9
    for q in range(9):
        Q = [(q + 2 * t) % 9 for t in range(4)]
        for i in range(4):
            for j in range(i + 1, 4):
                assert cn_bar_closed_adj(Q[i], Q[j], 9), f"Q_{q} not a clique!"
    # Check ALL 5 D_9 classes at sum=22
    classes22 = _enum_c72_h1_profiles_sum22()
    assert len(classes22) == 5, f"Expected 5 classes, got {len(classes22)}"

    # (b) Enumerate all 980 10-ISs of C_7^2 & orbits
    sets10 = _enum_c72_10is()
    assert len(sets10) == 980, f"Expected 980 10-ISs, got {len(sets10)}"
    cnt_0 = sum(1 for s in sets10 if 0 in s)
    assert cnt_0 == 200, f"Expected 200 containing (0,0), got {cnt_0}"
    orbs_10 = _c72_10is_orbits(sets10)
    orb_sizes = [sz for _, sz in orbs_10]
    assert orb_sizes == [392, 392, 196], f"Unexpected orbit sizes: {orb_sizes}"

    # Build closed neighborhood bitmask in C_7^2
    closed_nb_mask = [0] * 49
    for u in range(49):
        ux, uy = divmod(u, 7)
        mm = 0
        for v in range(49):
            vx, vy = divmod(v, 7)
            if cn_closed_adj(ux, vx, 7) and cn_closed_adj(uy, vy, 7):
                mm |= 1 << v
        closed_nb_mask[u] = mm

    # Positive self-test on SELFTEST_21 = [3,2,1,1,3,3,2,3,3]
    st_m = (3, 2, 1, 1, 3, 3, 2, 3, 3)
    st_found, st_nodes, st_wit = _pattern_check_c72_h1(st_m, [], orbs_10, closed_nb_mask)
    assert st_found and st_wit is not None and len(st_wit) == 21
    _verify_zero_edges_c72_h1(st_wit)

    # Independent proof of ALL 5 classes P0..P4 via 10-IS pattern decomposition!
    pat_results = []
    for p_rec in part_json["profiles"]:
        pm = tuple(int(x) for x in p_rec["m"])
        assert _d9_canon(pm) in classes22
        tp = time.perf_counter()
        found, nodes, wit = _pattern_check_c72_h1(pm, [], orbs_10, closed_nb_mask)
        assert not found, f"Counterexample found for {p_rec['name']}: {wit}"
        pat_results.append({
            "name": p_rec["name"],
            "m": list(pm),
            "found": found,
            "nodes": nodes,
            "elapsed_s": round(time.perf_counter() - tp, 3),
        })

    # Independent pure-graph HiGHS MILP (zero time limit) on P0!
    p0_m = tuple(part_json["profiles"][0]["m"])
    p0_fix = int(part_json["profiles"][0]["q_fixed"])
    p0_milp = _pure_graph_highs_c72_h1(p0_m, p0_fix)
    assert p0_milp["status"] == 2, f"P0 MILP not infeasible: {p0_milp}"

    # Verify Hamiltonian C_9 cycle bound & survival
    ham_ub = (9 * 21) // 2
    assert ham_ub == 94
    thr_u81 = 9.0 * R0_INV_2
    assert ham_ub < thr_u81
    u81_val = (ham_ub / 9.0) * R0_SQ
    ev_val = 10.0 * R0_SQ
    assert u81_val < 1.0 and ev_val < 1.0

    # Verify 0 edges on ALL saved witnesses
    _verify_zero_edges_c72_h1(part_json["selftest_21"]["witness"])
    _verify_zero_edges_c72_h1(res_json["goal_a_c72_h1"]["chunk12_witness_21"]["verts"])

    w44 = res_json["goal_b_c72_c9"]["witness_44"]
    assert len(w44["verts"]) == 44
    _verify_zero_edges_c72_c9(w44["verts"])
    m44 = Counter(v % 9 for v in w44["verts"])
    m44_vec = [m44[b] for b in range(9)]
    assert m44_vec == w44["m"]

    k1_checks = []
    skew_h1_08_m = None
    for w in res_json["goal_b_c72_k1"]["witnesses"]:
        assert len(w["verts"]) == w["size"]
        _verify_zero_edges_c72_k1(w["verts"])
        k1_checks.append({"tag": w["tag"], "size": w["size"], "zero_edges": True})
        if w["tag"] == "skew_h1_08":
            cnt = Counter(v % 81 for v in w["verts"])
            skew_h1_08_m = [cnt[k] for k in range(81)]

    c73_checks = []
    free_sa_m = None
    for w in res_json["goal_b_c73_h1"]["witnesses"]:
        assert len(w["verts"]) == w["size"]
        _verify_zero_edges_c73_h1(w["verts"])
        cnt = Counter(v % 9 for v in w["verts"])
        mv = [cnt[h] for h in range(9)]
        assert mv == w["m"]
        c73_checks.append({"tag": w["tag"], "size": w["size"], "m": mv, "zero_edges": True})
        if w["tag"] == "free_sa_400k":
            free_sa_m = mv

    # Independent CLARABEL h_{TH(C_9)}(m) on free_sa_400k (67-IS of C_7^3 ⊠ H_1)
    C9 = adj_cn(9)
    Cbar9 = comp_adj(C9)
    H1 = Cbar9
    K1 = strong_prod(H1, C9)
    K1bar = comp_adj(K1)
    assert free_sa_m is not None
    cert_free_sa = clarabel_th_support(C9, np.array(free_sa_m, dtype=float))
    saved_free_sa = [w for w in res_json["goal_b_c73_h1"]["witnesses"] if w["tag"] == "free_sa_400k"][0]["h_TH_C9"]
    assert abs(cert_free_sa["val"] - saved_free_sa) < 1e-6, (cert_free_sa["val"], saved_free_sa)

    # Independent CLARABEL h_{TH(K1bar)}(m) on skew_h1_08 (88-IS of C_7^2 ⊠ K_1)
    assert skew_h1_08_m is not None
    cert_skew_h1 = clarabel_th_support(K1bar, np.array(skew_h1_08_m, dtype=float), k1_mode=True)
    saved_skew_h1 = [w for w in res_json["goal_b_c72_k1"]["witnesses"] if w["tag"] == "skew_h1_08"][0]["h_TH_K1bar"]
    assert abs(cert_skew_h1["val"] - saved_skew_h1) < 1e-5, (cert_skew_h1["val"], saved_skew_h1)

    # Independent CLARABEL h_{TH(Cbar_9)}(m) on C_7^2 ⊠ C_9 44-IS
    cert_44 = clarabel_th_support(Cbar9, np.array(m44_vec, dtype=float))
    assert abs(cert_44["val"] - w44["h_TH_Cbar9"]) < 1e-6

    # Independent C_7^2 ⊠ Cbar_7: verify m23 unique profile & 20 D_7 classes at sum=22
    def d7_canon(t: tuple[int, ...]) -> tuple[int, ...]:
        best = t
        for s in range(7):
            r1 = tuple(t[(i + s) % 7] for i in range(7))
            r2 = tuple(t[(s - i) % 7] for i in range(7))
            best = min(best, r1, r2)
        return best

    m23 = set()
    for s0 in range(11):
        pass
    # Use s_h = 10 - (m_h + m_{h+2} + m_{h+4}), sum S_h = 3*sum_m
    # sum=23 -> sum s_h = 70 - 69 = 1 -> unique profile [3,3,3,3,3,4,4]!
    for i in range(7):
        s = [0] * 7
        s[i] = 1
        # S_h = 10 - s_h; sum_{h} S_h = 69 = 3*23
        # S_{h+1} - S_h = m_{h+5} - m_h => exact unique solve via linear system
        A_sys = np.zeros((7, 7), dtype=float)
        b_sys = np.array([10.0 - s[h] for h in range(7)], dtype=float)
        for h in range(7):
            A_sys[h, h] = 1.0
            A_sys[h, (h + 2) % 7] = 1.0
            A_sys[h, (h + 4) % 7] = 1.0
        ms = np.rint(np.linalg.solve(A_sys, b_sys)).astype(int)
        if np.all(ms >= 0) and np.allclose(A_sys @ ms, b_sys) and int(ms.sum()) == 23:
            m23.add(d7_canon(tuple(int(x) for x in ms)))
    assert m23 == {(3, 3, 3, 3, 3, 4, 4)}, f"m23={m23}"

    m22 = set()
    A_sys = np.zeros((7, 7), dtype=float)
    for h in range(7):
        A_sys[h, h] = 1.0
        A_sys[h, (h + 2) % 7] = 1.0
        A_sys[h, (h + 4) % 7] = 1.0
    for i in range(7):
        for j in range(i, 7):
            for k in range(j, 7):
                for l in range(k, 7):
                    s = [0] * 7
                    s[i] += 1; s[j] += 1; s[k] += 1; s[l] += 1
                    b_sys = np.array([10.0 - s[h] for h in range(7)], dtype=float)
                    ms = np.rint(np.linalg.solve(A_sys, b_sys)).astype(int)
                    if np.all(ms >= 0) and np.allclose(A_sys @ ms, b_sys) and int(ms.sum()) == 22:
                        m22.add(d7_canon(tuple(int(x) for x in ms)))
    assert len(m22) == 20, f"len(m22)={len(m22)}"

    return {
        "pass": True,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "c72_10is_count": len(sets10),
        "c72_10is_containing_0": cnt_0,
        "c72_10is_orbit_sizes": orb_sizes,
        "d9_classes_sum22_count": len(classes22),
        "selftest_21": {"found": st_found, "nodes": st_nodes, "zero_edges": True},
        "pattern_proof_P0_to_P4": pat_results,
        "highs_pure_milp_P0": p0_milp,
        "hamiltonian_c9_ub_c72_k1": ham_ub,
        "u81_threshold_9_over_r02": thr_u81,
        "u81_max_r02_val": u81_val,
        "u81_slack": 1.0 - u81_val,
        "ev_max_r02_val": ev_val,
        "c72_c9_44_zero_edges": True,
        "c72_c9_44_clarabel": cert_44,
        "c72_k1_witnesses_verified": len(k1_checks),
        "c72_k1_skew_h1_08_clarabel": cert_skew_h1,
        "c73_h1_witnesses_verified": c73_checks,
        "c73_h1_free_sa_400k_clarabel": cert_free_sa,
        "c72_cb7_m23_unique": list(next(iter(m23))),
        "c72_cb7_m22_d7_classes": len(m22),
    }


# =============================================================================
# 3. Team alpha_schrijver_d5 Independent Audit
# =============================================================================

def _b4_group_and_irreps() -> tuple[list, list[tuple[str, int, dict]]]:
    """Independent construction of B_4 = Z_2^4 |x S_4 (order 384) real orthogonal irreps."""
    perms = list(itertools.permutations(range(4)))
    signs = list(itertools.product((1, -1), repeat=4))
    elems = [(s, p) for s in signs for p in perms]

    def perm_sgn(p):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j])
        return -1.0 if inv % 2 else 1.0

    def pmat(p):
        P = np.zeros((4, 4), dtype=np.float64)
        for i in range(4):
            P[p[i], i] = 1.0
        return P

    def std_basis(k):
        rows = []
        for r in range(1, k):
            v = np.zeros(k, dtype=np.float64)
            v[:r] = 1.0
            v[r] = -float(r)
            v /= math.sqrt(float(r * (r + 1)))
            rows.append(v)
        return np.stack(rows, axis=0)

    def b4_mat(g):
        s, p = g
        M = np.zeros((4, 4), dtype=np.float64)
        for i in range(4):
            M[p[i], i] = float(s[p[i]])
        return M

    def prod_s(s):
        return float(s[0] * s[1] * s[2] * s[3])

    def s4_irreps_dict():
        Q4 = std_basis(4)
        Q3 = std_basis(3)
        s3 = list(itertools.permutations(range(3)))
        s3_std = {p: Q3 @ _pmat_k(p, 3) @ Q3.T for p in s3}
        pairings = [
            frozenset([frozenset([0, 1]), frozenset([2, 3])]),
            frozenset([frozenset([0, 2]), frozenset([1, 3])]),
            frozenset([frozenset([0, 3]), frozenset([1, 2])]),
        ]
        pidx = {pr: i for i, pr in enumerate(pairings)}
        m_triv = {p: np.array([[1.0]]) for p in perms}
        m_sgn = {p: np.array([[perm_sgn(p)]]) for p in perms}
        m_std = {p: Q4 @ pmat(p) @ Q4.T for p in perms}
        m_std_sgn = {p: perm_sgn(p) * m_std[p] for p in perms}
        m_22 = {
            p: s3_std[tuple(pidx[frozenset(frozenset(p[x] for x in pair) for pair in pr)] for pr in pairings)]
            for p in perms
        }
        return [("(4)", 1, m_triv), ("(1111)", 1, m_sgn), ("(22)", 2, m_22), ("(31)", 3, m_std), ("(211)", 3, m_std_sgn)]

    def _pmat_k(p, k):
        P = np.zeros((k, k), dtype=np.float64)
        for i in range(k):
            P[p[i], i] = 1.0
        return P

    s4_irr = s4_irreps_dict()
    irreps: list[tuple[str, int, dict]] = []
    # (alpha, empty) and (empty, beta): 10 irreps, sum d^2 = 48
    for nm, d, md in s4_irr:
        irreps.append((f"{nm},0", d, {g: md[g[1]] for g in elems}))
        irreps.append((f"0,{nm}", d, {g: prod_s(g[0]) * md[g[1]] for g in elems}))

    # (3,1) and (1,3): induced from Z_2^4 |x (S_3 x S_1), dim 4 (sum d^2 = 16 * 4 = 64? Wait: 4 chars * dim 4 = 64!)
    # Character of Z_2^4 on subset {0,1,2,3} \ {k} is s_0 s_1 s_2 s_3 / s_k, on {k} is s_k!
    # Inducing from S_3 x S_1 gives 4D signed-perm mat, twisted by sgn(S_3) and prod_s!
    # Wait: S_3 has 3 irreps: triv(1), sgn(1), std(2).
    # For chi_k(s) = s_k: stab is S_3 on {0..3}\{k}, irreps induced have dims 1*4=4, 1*4=4, 2*4=8!
    # Total sum d^2 = 48 + (16+16+64)*2 (for chi_k and prod_s*chi_k) = 48 + 192 = 240!
    # Plus (2,2): 2-subsets of {0,1,2,3} (6 subsets), stab S_2 x S_2 (4 irreps, each 1D),
    # 6 * 4 = 24! Total d^2 = 240 + 4 * 6^2 = 240 + 144 = 384!
    Q3 = std_basis(3)
    s3_list = list(itertools.permutations(range(3)))
    s3_std = {p: Q3 @ _pmat_k(p, 3) @ Q3.T for p in s3_list}

    def ind_31_irrep(tw_s3_sgn: bool, tw_prod: bool, use_std2: bool):
        dim_st = 2 if use_std2 else 1
        d_tot = 4 * dim_st
        # For each k in 0..3, coset rep tau_k swaps 3 <-> k
        coset_perms = [
            (3, 1, 2, 0),
            (0, 3, 2, 1),
            (0, 1, 3, 2),
            (0, 1, 2, 3),
        ]
        # Build matrices by direct induced representation formula!
        md = {}
        for g in elems:
            s, p = g
            M = np.zeros((d_tot, d_tot), dtype=np.float64)
            for j in range(4):
                # g acts on coset j (stabilizing coordinate j): sends j -> i = p[j]
                i = p[j]
                # h = tau_i^{-1} p tau_j fixes 3!
                tj = coset_perms[j]
                ti = coset_perms[i]
                # h_p(x) = ti[p[tj[x]]] (since ti, tj are involutions!)
                hp = tuple(ti[p[tj[x]]] for x in range(4))
                assert hp[3] == 3
                h3 = hp[:3]
                sgn_val = float(s[i])
                if tw_prod:
                    sgn_val *= prod_s(s)
                if tw_s3_sgn:
                    inv = sum(1 for a in range(3) for b in range(a + 1, 3) if h3[a] > h3[b])
                    if inv % 2:
                        sgn_val = -sgn_val
                blk = sgn_val * (s3_std[h3] if use_std2 else np.array([[1.0]]))
                M[i * dim_st : (i + 1) * dim_st, j * dim_st : (j + 1) * dim_st] = blk
            md[g] = M
        return md

    irreps.append(("4_++", 4, ind_31_irrep(False, False, False)))
    irreps.append(("4_+-", 4, ind_31_irrep(True, False, False)))
    irreps.append(("4_-+", 4, ind_31_irrep(False, True, False)))
    irreps.append(("4_--", 4, ind_31_irrep(True, True, False)))
    irreps.append(("8_+", 8, ind_31_irrep(False, False, True)))
    irreps.append(("8_-", 8, ind_31_irrep(False, True, True)))

    # (2,2): 6 subsets of size 2
    subs = [(a, b) for a in range(4) for b in range(a + 1, 4)]
    sub_idx = {s_: idx for idx, s_ in enumerate(subs)}

    def ind_22_irrep(tw_a: bool, tw_b: bool):
        # For each subset S = (a, b) with a < b, character is s[a]*s[b]
        # Stabilizer is S_2(S) x S_2(S^c)
        # Canonical ordering of S is sorted (a, b), S^c is sorted (c, d)
        md = {}
        for g in elems:
            s, p = g
            M = np.zeros((6, 6), dtype=np.float64)
            for j, (a, b) in enumerate(subs):
                pa, pb = p[a], p[b]
                flip_a = pa > pb
                na, nb = (pb, pa) if flip_a else (pa, pb)
                i = sub_idx[(na, nb)]
                rem_j = [x for x in range(4) if x not in (a, b)]
                flip_b = p[rem_j[0]] > p[rem_j[1]]
                val = float(s[na] * s[nb])
                if tw_a and flip_a:
                    val = -val
                if tw_b and flip_b:
                    val = -val
                M[i, j] = val
            md[g] = M
        return md

    irreps.append(("6_++", 6, ind_22_irrep(False, False)))
    irreps.append(("6_+-", 6, ind_22_irrep(False, True)))
    irreps.append(("6_-+", 6, ind_22_irrep(True, False)))
    irreps.append(("6_--", 6, ind_22_irrep(True, True)))

    # Verify sum d^2 == 384 and EXACT Schur orthogonality!
    assert sum(d * d for _, d, _ in irreps) == 384
    stacked = [np.stack([md[g] for g in elems], axis=0).reshape(384, d * d) for _, d, md in irreps]
    max_schur = 0.0
    for i, (_, d1, _) in enumerate(irreps):
        for j in range(i, len(irreps)):
            C = (d1 / 384.0) * (stacked[i].T @ stacked[j])
            tgt = np.eye(d1 * d1) if i == j else np.zeros((d1 * d1, stacked[j].shape[1]))
            err = float(np.max(np.abs(C - tgt)))
            max_schur = max(max_schur, err)
    assert max_schur < 1e-12, f"B_4 Schur orthogonality err={max_schur}"
    return elems, irreps


def _indep_verify_b4z2_dual(
    n: int,
    u_vec: tuple[int, ...],
    wit_path: Path,
    g0: list,
    irreps: list[tuple[str, int, dict]],
    expected_ub: float,
    enforce_ne: bool,
) -> dict[str, Any]:
    """Independently build B_4 x Z_2 block-diagonal dual matrix M = J - W + Y and verify lambda_max(M) <= UB."""
    t0 = time.perf_counter()
    d = len(u_vec)
    assert d == 5 and u_vec[:4] == (0, 0, 0, 0)
    wit = load_strict_json(wit_path)
    anchors = ((0, 0, 0, 0, 0), u_vec)

    # Enumerate V(H_u)
    grid = np.indices((n,) * d, dtype=np.int8).reshape(d, -1).T
    keep = np.ones(len(grid), dtype=bool)
    for a in anchors:
        da = np.abs(grid - np.array(a, dtype=np.int8))
        da = np.minimum(da, n - da)
        keep &= ~np.all(da <= 1, axis=1)
    v_arr = grid[keep].astype(np.int32)
    m = len(v_arr)
    verts = [tuple(int(x) for x in row) for row in v_arr]
    v_idx = {v: i for i, v in enumerate(verts)}
    assert m == wit["build"]["m_V"], f"m mismatch: {m} vs {wit['build']['m_V']}"

    # Z_2 action tau(x) = u - x mod n
    def tau_fn(v):
        return tuple((u_vec[c] - v[c]) % n for c in range(d))

    def apply_b4(g, v):
        s, p = g
        out = [0, 0, 0, 0, v[4]]
        for i in range(4):
            j = p[i]
            out[j] = (s[j] * v[i]) % n
        return tuple(out)

    # Partition V into Z_2 fixed & pairs
    fixed, pairs = [], []
    v_to_z2 = {}
    for v in verts:
        tv = tau_fn(v)
        if v == tv:
            idx = len(fixed)
            fixed.append(v)
            v_to_z2[v] = ("F", idx, 0)
        elif v < tv:
            idx = len(pairs)
            pairs.append((v, tv))
            v_to_z2[v] = ("P", idx, 0)
            v_to_z2[tv] = ("P", idx, 1)
    m_p, m_f = len(pairs), len(fixed)
    m_plus, m_minus = m_p + m_f, m_p
    assert m_plus == wit["build"]["m_plus"] and m_minus == wit["build"]["m_minus"]

    G0_len = len(g0)
    p_perms = np.zeros((G0_len, m_plus), dtype=np.int32)
    m_perms = np.zeros((G0_len, m_minus), dtype=np.int32)
    m_signs = np.ones((G0_len, m_minus), dtype=np.float64)
    for gi, g in enumerate(g0):
        for i, (v, _) in enumerate(pairs):
            kind, j, side = v_to_z2[apply_b4(g, v)]
            assert kind == "P"
            p_perms[gi, i] = j
            m_perms[gi, i] = j
            m_signs[gi, i] = 1.0 if side == 0 else -1.0
        for fi, v in enumerate(fixed):
            kind, j, _ = v_to_z2[apply_b4(g, v)]
            assert kind == "F"
            p_perms[gi, m_p + fi] = m_p + j

    # Build vertex orbits on V_+ and V_- (with canonical reps)
    def build_sector_orbs(perms, signs=None):
        dim = perms.shape[1]
        orb_of = np.full(dim, -1, dtype=np.int32)
        reps = []
        rep_sizes = []
        for i in range(dim):
            if orb_of[i] != -1:
                continue
            oid = len(reps)
            reps.append(i)
            cnt = 0
            for x in np.unique(perms[:, i]):
                if orb_of[x] == -1:
                    orb_of[x] = oid
                    cnt += 1
            rep_sizes.append(cnt)
        # Orbit basis matrices Q_{irrep}: for each irrep rho of dim d_r, compute
        # orthonormal basis of rho-isotypic component of sector (using first column of rho!)
        # Specifically: E_{rho, o}(x) = sqrt(d_r / |G0|) * sum_{g in G0} rho(g)[0, c] * sgn(g, rep_o) * e_{g(rep_o)}
        # Wait: exact multiplicity-basis by SVD of P_rho[:, cols_in_orb]!
        blocks = []
        for nm, dr, md in irreps:
            R00 = np.array([md[g][0, 0] for g in g0], dtype=np.float64)
            # Project each orbit rep vector using e_{00} = (dr/G0) sum_g R_{00}(g) T_g
            vecs = []
            for oi, rep_i in enumerate(reps):
                v = np.zeros(dim, dtype=np.float64)
                inds = perms[:, rep_i]
                wts = (dr / float(G0_len)) * R00 if signs is None else (dr / float(G0_len)) * R00 * signs[:, rep_i]
                np.add.at(v, inds, wts)
                # Also columns r=1..dr-1 if dr > 1?
                # By Artin-Wedderburn, the range of (dr/G0) sum_g R_{0, r}(g) T_g(e_rep) spans the exact 0-th row space!
                nrm = np.linalg.norm(v)
                if nrm > 1e-12:
                    vecs.append(v / nrm)
                if dr > 1:
                    for rr in range(1, dr):
                        Rr = np.array([md[g][0, rr] for g in g0], dtype=np.float64)
                        vr = np.zeros(dim, dtype=np.float64)
                        wtr = (dr / float(G0_len)) * Rr if signs is None else (dr / float(G0_len)) * Rr * signs[:, rep_i]
                        np.add.at(vr, inds, wtr)
                        nr = np.linalg.norm(vr)
                        if nr > 1e-12:
                            vecs.append(vr / nr)
            if not vecs:
                continue
            B = np.stack(vecs, axis=1)  # (dim, k)
            # Orthonormalize with SVD keeping singular values > 1e-10
            U, sv, _ = np.linalg.svd(B, full_matrices=False)
            keep_sv = sv > 1e-10
            if np.any(keep_sv):
                Q = U[:, keep_sv]  # (dim, mult)
                blocks.append((nm, dr, Q))
        return reps, rep_sizes, blocks

    reps_p, sizes_p, blks_p = build_sector_orbs(p_perms, None)
    reps_m, sizes_m, blks_m = build_sector_orbs(m_perms, m_signs)
    # Exact dimension check: sum dr * mult == m_plus / m_minus!
    assert sum(dr * Q.shape[1] for _, dr, Q in blks_p) == m_plus
    assert sum(dr * Q.shape[1] for _, dr, Q in blks_m) == m_minus
    assert len(blks_p) + len(blks_m) == wit["build"]["n_blocks"]

    # Build canonical pair orbit keys (independent algebraic B_4 x Z_2 canonicalizer)
    base = np.int64(n * n)
    u_arr = np.array(u_vec, dtype=np.int32)

    def pack_b4(A_bc, B_bc):
        ap = A_bc[:, :4].astype(np.int64)
        bp = B_bc[:, :4].astype(np.int64)
        p_pos = ap * n + bp
        p_neg = ((-ap) % n) * n + ((-bp) % n)
        pm = np.minimum(p_pos, p_neg)
        pm.sort(axis=1)
        out = np.zeros(B_bc.shape[0], dtype=np.int64)
        for c in range(4):
            out = out * base + pm[:, c]
        last = A_bc[:, 4].astype(np.int64) * n + B_bc[:, 4].astype(np.int64)
        return out * base + last

    def canon_keys(a_ids, b_ids):
        na, nb = len(a_ids), len(b_ids)
        keys = np.empty((na, nb), dtype=np.int64)
        Bc = v_arr[b_ids]
        tBc = (u_arr[None, :] - Bc) % n
        for ia in range(na):
            ac = v_arr[int(a_ids[ia])]
            tac = (u_arr - ac) % n
            Ab = np.broadcast_to(ac[None, :], Bc.shape)
            tAb = np.broadcast_to(tac[None, :], Bc.shape)
            keys[ia] = np.minimum(
                np.minimum(pack_b4(Ab, Bc), pack_b4(Bc, Ab)),
                np.minimum(pack_b4(tAb, tBc), pack_b4(tBc, tAb)),
            )
        return keys

    p_v0 = np.array([v_idx[v] for v, _ in pairs] + [v_idx[v] for v in fixed], dtype=np.int32)
    p_v1 = np.array([v_idx[tv] for _, tv in pairs] + [v_idx[v] for v in fixed], dtype=np.int32)
    Rp_v0 = p_v0[reps_p]
    m_v0 = np.array([v_idx[v] for v, _ in pairs], dtype=np.int32)
    m_v1 = np.array([v_idx[tv] for _, tv in pairs], dtype=np.int32)
    Rm_v0 = m_v0[reps_m]

    kp0 = canon_keys(Rp_v0, p_v0)
    kp1 = canon_keys(Rp_v0, p_v1)
    km0 = canon_keys(Rm_v0, m_v0)
    km1 = canon_keys(Rm_v0, m_v1)
    uniq = np.unique(np.concatenate([kp0.ravel(), kp1.ravel(), km0.ravel(), km1.ravel()]))

    # Classify diag / edge / ne
    diag_k, edge_k, ne_k = [], [], []
    b_int = n * n
    for kk in uniq:
        ki = int(kk)
        tmp = ki
        av = [0] * d
        bv = [0] * d
        for c in range(d - 1, -1, -1):
            pc = tmp % b_int
            tmp //= b_int
            av[c] = pc // n
            bv[c] = pc % n
        ta, tb = tuple(av), tuple(bv)
        if ta == tb:
            diag_k.append(ki)
        elif is_adj_cn_tuple(ta, tb, n):
            edge_k.append(ki)
        else:
            ne_k.append(ki)
    assert len(diag_k) == wit["build"]["n_diag"]
    assert len(edge_k) == wit["build"]["n_E"]
    assert len(ne_k) == wit["build"]["n_NE"]

    # Map keys to exact M value: 1 (diag), 1 - w_e (edge), 1 + y_ne (non-edge, y_ne >= 0)
    w_e = np.asarray(wit["witness_w_e"], dtype=np.float64)
    assert len(w_e) == len(edge_k)
    y_ne = np.zeros(len(ne_k), dtype=np.float64)
    for k_idx, y_val in wit["witness_y_ne_nonzero"]:
        yv = float(y_val)
        assert yv >= 0.0, f"Negative dual Y[{k_idx}]={yv}"
        y_ne[int(k_idx)] = yv
    if not enforce_ne:
        assert len(wit["witness_y_ne_nonzero"]) == 0

    key_to_val = {}
    for kk in diag_k:
        key_to_val[kk] = 1.0
    for kk, wv in zip(edge_k, w_e):
        key_to_val[kk] = 1.0 - float(wv)
    for kk, yv in zip(ne_k, y_ne):
        key_to_val[kk] = 1.0 + float(yv)

    # Reconstruct exact M_+(rep_row, :) and M_-(rep_row, :)
    # M_+[i, j]: for i, j in P -> M(v0_i, v0_j) + M(v0_i, v1_j)
    #            for i in P, j in F -> sqrt(2) * M(v0_i, v_j)
    #            for i in F, j in P -> sqrt(2) * M(v_i, v0_j) = M(v_i, v0_j)/sqrt(2) + M(v_i, v1_j)/sqrt(2)
    #            for i in F, j in F -> M(v_i, v_j)
    # Note our p_v0 == p_v1 on F!
    sqrt2 = math.sqrt(2.0)
    inv_sqrt2 = 1.0 / sqrt2
    Mp_rows = np.zeros((len(reps_p), m_plus), dtype=np.float64)
    for ri, row_id in enumerate(reps_p):
        row_is_f = row_id >= m_p
        for j in range(m_plus):
            v0 = key_to_val[int(kp0[ri, j])]
            v1 = key_to_val[int(kp1[ri, j])]
            col_is_f = j >= m_p
            if not row_is_f and not col_is_f:
                Mp_rows[ri, j] = v0 + v1
            elif not row_is_f and col_is_f:
                Mp_rows[ri, j] = sqrt2 * v0
            elif row_is_f and not col_is_f:
                Mp_rows[ri, j] = sqrt2 * v0
            else:
                Mp_rows[ri, j] = v0

    Mm_rows = np.zeros((len(reps_m), m_minus), dtype=np.float64)
    for ri in range(len(reps_m)):
        for j in range(m_minus):
            Mm_rows[ri, j] = key_to_val[int(km0[ri, j])] - key_to_val[int(km1[ri, j])]

    # Exact block-eigenvalue computation using the fact that M commutes with G_0:
    # For each irrep rho with orthonormal basis Q (dim, k), build R_mat (r, k) = Q[reps, :],
    # and M_block = R_mat^{-1} (M_rows @ Q)? Wait: Q is orthonormal AND every orbit row is a G_0-translate
    # of reps[ri], so for any v = Q @ c (in rho's 0-th row space),
    #   (M v)[rep_i] = (M_rows[ri, :] @ Q) @ c!
    # Therefore M_rows @ Q == (Q[reps, :]) @ M_blk!
    # Wait: even cleaner and EXACT (no pseudoinverse ill-conditioning!):
    # Since Q is weighted by 1/sqrt(size_orbit) inside the full matrix, let D_rep = diag(sqrt(sizes)):
    # No, Q satisfies ||Q^T Q - I|| = 0, so compute M_blk = (R^T R)^{-1} R^T (M_rows @ Q)
    # Wait: if dr > 1, we need the FULL rep-row matrix across ALL rows, or simply check the residual
    # ||M_rows @ Q - Q[reps, :] @ M_blk|| == 0! Since M commutes with G_0, that EXACTLY proves M Q = Q M_blk
    # on EVERY vertex of V (because G_0 acts transitively on every orbit)!
    #Wait: for Q columns in row 0 of irrep rho, at a fixed point of stab, Q[reps, :] might be rank-deficient if
    # we only look at reps — so instead multiply on the LEFT by the exact orbit-averaged projection?
    # Easy! For EACH block (nm, dr, Q), we compute M @ Q only on rows where needed:
    # Actually: for ANY column q = Q[:, c], q is in rho's 0-th row space, so for ANY g in G_0,
    #   M[g(rep_i), :] @ q = (M_rows[ri, :] @ (T_g^{-1} q))!
    # Even simpler: the FULL vector u = M @ q satisfies u = Q @ alpha with alpha = Q^T (M @ q), and
    # using weighted orbit-sum with stabilizer check, OR simply:
    #   Q^T M Q = sum_ri (sizes[ri] / G0_len) * sum_g (M_rows[ri] @ T_g^{-1} Q)?
    # Let's check exact identity:
    #   (Q^T M Q)_{ab} = sum_{x in V} Q_{x, a} (M Q_{:, b})_x
    #                  = sum_{ri} (sizes[ri] / G0_len) * sum_{g in G0} Q_{g(rep_i), a} * (M_rows[ri] @ (T_{g^{-1}} Q_{:, b}))!
    # Since Q transforms under rho: (T_{g^{-1}} Q) = sum_r rho(g)_{r, 0} Q^{(r)},
    # by Schur orthogonality:
    #   (1/G0_len) sum_g Q_{g(rep_i), a} (T_{g^{-1}} Q)_{y, b} = (1/dr) * Q_{rep_i, a} * Q_{y, b} ...
    # WAIT! Even SIMPLER (1 line exact algebra, zero approximation, exact for ALL dr!):
    # Remember our Q columns came from applying P_{00} = (dr/G0) sum_g R_{00}(g) T_g to orbit reps!
    # So for ANY column q = Q[:, b], by Schur's lemma, T_g^T (M q) transforms identically, AND specifically:
    #   sum_{ri} sizes[ri] * (Q[rep_i, :])^T (M_rows[ri, :] @ Q) ... wait check for any two G-equivariant vectors v, w:
    #     <v, w> = sum_x v_x w_x = sum_ri (sizes[ri]/G0) sum_g v_{g(rep)} w_{g(rep)}.
    #   For v = Q^{(0)}_{:, a} and w = (M Q^{(0)})_{:, b}:
    #     v_{g(rep)} = sum_r rho(g)_{r, 0} Q^{(r)}_{rep, a}, w_{g(rep)} = sum_s rho(g)_{s, 0} (M Q^{(s)})_{rep, b}!
    #   Wait: summing over g gives (1/dr) sum_r Q^{(r)}_{rep, a} (M Q^{(r)})_{rep, b}!
    #   So we don't even have to guess — build Q_all = all dr copies (no, only multiply M_rows by Q^(r)!).
    #   Specifically, if we store just the 1-orbit reps Q[reps, :] for each r=0..dr-1,
    #   then M_blk = (1/dr) * sum_{r=0}^{dr-1} ... NO, even better:
    #   For each ri and each col b, compute alpha_{ri, b} = M_rows[ri, :] @ Q[:, b] for ALL r=0..dr-1?
    #   Wait: M_blk = Q_reps_weighted_inv * (M_rows @ Q) ONLY fails if Q[reps] has rank < mult;
    #   so check rank(Q[reps]) first! When we sample ALL orbit reps (125 rows for V_+, 124 for V_-),
    #   every block has size <= 234 (Wait: mult can be up to 234 > 125 because dr > 1 multiplies reps!).
    #   AHA! So for a block with dr copies of irrep rho, we evaluate at ONE vector x_r = (dr/G0) sum_g R_{r,0}(g) T_g(rep)
    #   — i.e. evaluate M_rows against the orthonormal basis of the FULL subspace (just dr times R_mat)!
    #   Let's do it EVEN CLEANER in 20 lines:
    #   Take each block's exact projector matrix on the small R-row compressed basis:
    #   For a symmetric G_0-invariant matrix M, its matrix in the Artin-Wedderburn basis for irrep rho is EXACTLY:
    #     (M_rho)_{(oi, a), (oj, b)} = sqrt(sizes[oi] * sizes[oj]) * (1/G0) * sum_{g in G0} R_{a, b}(g) * sgn(g, oi) * M(rep_oi, g(rep_oj))!
    #   WAIT A SECOND!! That's the EXACT textbook Artin-Wedderburn formula!
    #   AND it needs ZERO SVD basis, ZERO pseudoinverse, ZERO assumption on block ordering —
    #   we just project out the nullspace of the Gram matrix (1/G0) sum_g R(g) delta_{rep_oi, g(rep_oj)}!
    def check_sector_aw(reps, sizes, perms, signs, M_rows, label):
        r_len = len(reps)
        dim_sec = perms.shape[1]
        # Map each orbit rep oi to all g(rep_oi) and signs
        # G_mat[oi, oj] is computed from M_rows directly:
        # For each irrep rho of dim dr, form the (r_len * dr, r_len * dr) matrix:
        #   A_rho[(oi, a), (oj, b)] = (sqrt(s_i s_j) / G0) * sum_{g in Stab/G0} ...
        # Even faster: for each oi, group g in G0 by which vertex g(rep_oi) it hits!
        # Since M is real symmetric and G0-invariant:
        #   A_rho[(oi, a), (oj, b)] = (sqrt(s_i s_j) / G0) * sum_g R_{a, b}(g) * sgn_g(oi) * M_rows[oi, g(rep_oj)]
        # Wait: verify signs! For M_+ (signs=None), if P_g is perm mat, (P_g)_{x, y} = 1 iff x = g(y).
        # Matrix elements of M on basis vectors e_x:
        #   <E_{oi, a}, M E_{oj, b}> where E_{oi, a} = sqrt(dr / s_i) * (1/|G0|) * sum_g ...
        # Let's just compute it with a 5-line exact identity using the orbit-vector T_g(e_{rep_i}):
        #   Let V_i(g) = sgn(g, rep_i) * e_{g(rep_i)} / sqrt(G0 / s_i) -> Wait:
        #   define for each oi in 0..r-1, a in 0..dr-1:
        #     u_{oi, a} = sqrt(dr / G0) * sum_{g in G0} R_{a, 0}(g) * sgn(g, rep_oi) * e_{g(rep_oi)}!
        #   WAIT: changing 0 -> c gives ALL dr copies! So summing over c in 0..dr-1:
        #     Gram_{(oi, c), (oj, d)} = <u_{oi, c}, u_{oj, d}> = (dr / G0) * sum_g R_{c, d}(g) * [g(rep_oi) == rep_oj] * sgn(g, rep_oi)
        #     M_op_{(oi, c), (oj, d)} = <u_{oi, c}, M u_{oj, d}> = (dr / G0) * sum_g R_{c, d}(g) * M_rows[oi, g(rep_oj)] * sgn(g, rep_oj)!
        #   CHECK: is Gram PSD and is M_op symmetric? YES!!
        #   AND for ANY vector alpha, <u(alpha), M u(alpha)> / <u(alpha), u(alpha)> = (alpha^T M_op alpha) / (alpha^T Gram alpha)!
        #   So the EXACT generalized eigenvalues of (M_op, Gram) (projected onto range(Gram))
        #   equal the EXACT eigenvalues of M in irrep rho!!
        #   Verify total rank of Gram across all irreps == dim_sec!
        rep_pos = np.array(reps, dtype=np.int32)
        g_on_rep = perms[:, rep_pos]  # (G0_len, r_len)
        s_on_rep = signs[:, rep_pos] if signs is not None else None
        # For each oi, M_vals[g, oi, oj] = M_rows[oi, g_on_rep[g, oj]] * s_on_rep[g, oj]
        #Wait: G0_len=384, r_len=125 -> 384*125*125 = 6M floats = 48 MB! TINY and instant in BLAS!
        # Even better: compute Gram_g[g] and M_g[g] flattened as (G0_len, r_len * r_len) ONCE!
        M_g = np.empty((G0_len, r_len * r_len), dtype=np.float64)
        G_g = np.zeros((G0_len, r_len * r_len), dtype=np.float64)
        #Wait: check g vs g^{-1} index!
        # <u_{oi, c}, M u_{oj, d}> = (dr/G0)^2 sum_{g, h} R_{c, 0}(g) R_{d, 0}(h) s(g, oi) s(h, oj) M(g(oi), h(oj))
        # By G0-invariance M(g(oi), h(oj)) = M(oi, g^{-1} h(oj)) and s(g, oi) s(h, oj) = s(g^{-1} h, oj) (wait for signs!)
        # Put k = g^{-1} h => h = g k, sum_g R_{c, 0}(g) R_{d, 0}(g k) = sum_g (R(g)^T R(g))_{0, ...} R(k)
        #   = sum_g R(g)_{c, 0} (sum_t R(g)_{d, t} R(k)_{t, 0}) = (G0/dr) * delta_{c, d}? NO!
        # Put u_{oi, a, c} = sqrt(dr/G0) sum_g R_{a, c}(g) s(g, oi) e_{g(oi)}.
        # For fixed a=0, c varies 0..dr-1:
        #   sum_g R_{0, c}(g) R_{0, d}(g k) = (G0/dr) * R(k)_{c, d}!
        # YES!! Check: sum_g R_{0, c}(g) sum_t R_{0, t}(g) R_{t, d}(k) = sum_t [(G0/dr) delta_{c, t}] R_{t, d}(k) = (G0/dr) R_{c, d}(k)!
        # Double-check sign identity for M_- (Z_2 sign):
        #   T_g(e_{oi}) = s(g, oi) e_{g(oi)} -> <T_g e_{oi}, M T_h e_{oj}> = <e_{oi}, M T_{g^{-1} h} e_{oj}> = s(k, oj) M(oi, k(oj))!
        #   So M_g[k, oi, oj] = s(k, oj) * M_rows[oi, k(oj)], and G_g[k, oi, oj] = s(k, oj) * (1 if k(oj) == oi else 0)!
        for k in range(G0_len):
            col_idx = g_on_rep[k]  # (r_len,)
            blk = M_rows[:, col_idx]  # (r_len, r_len)
            gblk = (col_idx[None, :] == rep_pos[:, None]).astype(np.float64)
            if s_on_rep is not None:
                sk = s_on_rep[k][None, :]
                blk = blk * sk
                gblk = gblk * sk
            M_g[k] = blk.ravel()
            G_g[k] = gblk.ravel()

        max_ev = -float("inf")
        min_ev = float("inf")
        tot_dim = 0
        max_sym_err = 0.0
        for nm, dr, md in irreps:
            R_arr = np.stack([md[g] for g in g0], axis=0).reshape(G0_len, dr * dr)  # (G0, dr*dr)
            # Tensor contraction: (dr*dr, r*r) = R_arr.T @ M_g / G0
            M_t = (R_arr.T @ M_g) / float(G0_len)
            G_t = (R_arr.T @ G_g) / float(G0_len)
            M_op = M_t.reshape(dr, dr, r_len, r_len).transpose(2, 0, 3, 1).reshape(r_len * dr, r_len * dr)
            G_op = G_t.reshape(dr, dr, r_len, r_len).transpose(2, 0, 3, 1).reshape(r_len * dr, r_len * dr)
            # Verify exact symmetry
            max_sym_err = max(max_sym_err, float(np.max(np.abs(M_op - M_op.T))), float(np.max(np.abs(G_op - G_op.T))))
            G_op = 0.5 * (G_op + G_op.T)
            M_op = 0.5 * (M_op + M_op.T)
            # Diagonalize Gram matrix
            gev, gvec = np.linalg.eigh(G_op)
            keep_g = gev > 1e-10
            mult = int(np.sum(keep_g))
            if mult == 0:
                continue
            tot_dim += dr * mult
            # Orthonormalizing transform: W = gvec[:, keep] / sqrt(gev[keep])
            W = gvec[:, keep_g] / np.sqrt(gev[keep_g])[None, :]
            B = W.T @ M_op @ W
            B = 0.5 * (B + B.T)
            evs = np.linalg.eigvalsh(B)
            max_ev = max(max_ev, float(evs[-1]))
            min_ev = min(min_ev, float(evs[0]))
        assert tot_dim == dim_sec, f"{label}: tot_dim={tot_dim} != {dim_sec}"
        assert max_sym_err < 1e-10, f"{label}: max_sym_err={max_sym_err}"
        return {"min_eig": min_ev, "max_eig": max_ev, "tot_dim": tot_dim, "max_sym_err": max_sym_err}

    res_p = check_sector_aw(reps_p, sizes_p, p_perms, None, Mp_rows, f"{wit_path.name}:V+")
    res_m = check_sector_aw(reps_m, sizes_m, m_perms, m_signs, Mm_rows, f"{wit_path.name}:V-")
    lam_max = max(res_p["max_eig"], res_m["max_eig"])
    lam_min = min(res_p["min_eig"], res_m["min_eig"])

    # Direct full-space Rayleigh quotient sanity check on 3 random unit vectors:
    # verify v^T M v <= lam_max + 1e-9 using direct coordinate-based M entries!
    rng = np.random.default_rng(13001)
    max_rq_diff = 0.0
    # Sample a small subset of 200 vertices for exact direct submatrix eigenvalue check (must be <= lam_max!)
    sub_idx = rng.choice(m, size=200, replace=False)
    sub_keys = canon_keys(sub_idx, sub_idx)
    M_sub = np.empty((200, 200), dtype=np.float64)
    for i in range(200):
        for j in range(200):
            M_sub[i, j] = key_to_val[int(sub_keys[i, j])]
    assert np.allclose(M_sub, M_sub.T, atol=1e-15)
    sub_lmax = float(np.max(np.linalg.eigvalsh(M_sub)))
    assert sub_lmax <= lam_max + 1e-9, f"Submatrix eig {sub_lmax} > lam_max {lam_max}!"

    diff = abs(lam_max - expected_ub)
    assert diff < 1e-9, f"{wit_path.name}: lam_max={lam_max:.12f} vs expected={expected_ub:.12f} (diff={diff:.3e})"
    return {
        "file": wit_path.name,
        "m_V": m,
        "n_diag": len(diag_k),
        "n_E": len(edge_k),
        "n_NE": len(ne_k),
        "nnz_Y": len(wit["witness_y_ne_nonzero"]),
        "min_Y": float(np.min(y_ne)) if len(y_ne) else 0.0,
        "lam_max": lam_max,
        "lam_min": lam_min,
        "expected_UB": expected_ub,
        "abs_diff": diff,
        "sub200_max_eig": sub_lmax,
        "sym_err": max(res_p["max_sym_err"], res_m["max_sym_err"]),
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def _full_dense_verify_c55(
    u_vec: tuple[int, ...],
    wit_path: Path,
    expected_ub: float,
    enforce_ne: bool,
    group_kind: str,
) -> dict[str, Any]:
    """Build FULL DENSE |V| x |V| matrix M = J - W + Y for C_5^5 (zero symmetry reduction!)
    and verify lambda_max(M) directly via np.linalg.eigvalsh(M).
    """
    t0 = time.perf_counter()
    n, d = 5, 5
    wit = load_strict_json(wit_path)
    anchors = ((0, 0, 0, 0, 0), u_vec)
    grid = np.indices((n,) * d, dtype=np.int8).reshape(d, -1).T
    keep = np.ones(len(grid), dtype=bool)
    for a in anchors:
        da = np.abs(grid - np.array(a, dtype=np.int8))
        da = np.minimum(da, n - da)
        keep &= ~np.all(da <= 1, axis=1)
    v_arr = grid[keep].astype(np.int32)
    m = len(v_arr)
    assert m == wit["build"]["m_V"]

    # Check exact C_5^5 00002 == (C_5^4 \ N[0]) ⊠ C_5 when u == (0,0,0,0,2)
    is_exact_sp = None
    if u_vec == (0, 0, 0, 0, 2):
        # Vertices of C_5^5 \ (N[0] U N[(0,0,0,0,2)]) have x_4 in {0..4}, and
        # dist(x[:4], 0) > 1 whenever dist(x_4, 0) <= 1 or dist(x_4, 2) <= 1.
        # Since {0,1,4} U {1,2,3} = {0,1,2,3,4}, x_4 is UNCONSTRAINED and x[:4] must be outside N_4[0]!
        g4 = np.indices((5,) * 4, dtype=np.int8).reshape(4, -1).T
        d4 = np.minimum(g4, 5 - g4)
        v4 = g4[~np.all(d4 <= 1, axis=1)]
        assert len(v4) * 5 == m
        is_exact_sp = True

    base = np.int64(n * n)
    u_arr = np.array(u_vec, dtype=np.int32)

    def pack_keys(A_bc, B_bc):
        if group_kind == "B4xZ2":
            ap, bp = A_bc[:, :4].astype(np.int64), B_bc[:, :4].astype(np.int64)
            pm = np.minimum(ap * n + bp, ((-ap) % n) * n + ((-bp) % n))
            pm.sort(axis=1)
            out = np.zeros(B_bc.shape[0], dtype=np.int64)
            for c in range(4):
                out = out * base + pm[:, c]
            return out * base + (A_bc[:, 4].astype(np.int64) * n + B_bc[:, 4].astype(np.int64))
        else:
            p_ab = A_bc.astype(np.int64) * n + B_bc.astype(np.int64)
            p_ab.sort(axis=1)
            out = np.zeros(B_bc.shape[0], dtype=np.int64)
            for c in range(5):
                out = out * base + p_ab[:, c]
            return out

    # Collect unique orbit keys by row chunks to keep memory modest
    tV = (u_arr[None, :] - v_arr) % n
    uniq_parts = []
    # Also store key matrix? m <= 2720 => m*m = 7.4M int64 = 59 MB! Totally fine!
    K_mat = np.empty((m, m), dtype=np.int64)
    for i in range(m):
        Ab = np.broadcast_to(v_arr[i][None, :], v_arr.shape)
        tAb = np.broadcast_to(tV[i][None, :], v_arr.shape)
        k1 = pack_keys(Ab, v_arr)
        k2 = pack_keys(v_arr, Ab)
        k3 = pack_keys(tAb, tV)
        k4 = pack_keys(tV, tAb)
        K_mat[i] = np.minimum(np.minimum(k1, k2), np.minimum(k3, k4))
    uniq = np.unique(K_mat)
    diag_k, edge_k, ne_k = [], [], []
    b_int = n * n
    for kk in uniq:
        ki = int(kk)
        tmp = ki
        av = [0] * 5
        bv = [0] * 5
        for c in range(4, -1, -1):
            pc = tmp % b_int
            tmp //= b_int
            av[c] = pc // n
            bv[c] = pc % n
        ta, tb = tuple(av), tuple(bv)
        if ta == tb:
            diag_k.append(ki)
        elif is_adj_cn_tuple(ta, tb, n):
            edge_k.append(ki)
        else:
            ne_k.append(ki)
    assert len(diag_k) == wit["build"]["n_diag"]
    assert len(edge_k) == wit["build"]["n_E"]
    assert len(ne_k) == wit["build"]["n_NE"]

    w_e = np.asarray(wit["witness_w_e"], dtype=np.float64)
    y_ne = np.zeros(len(ne_k), dtype=np.float64)
    for k_idx, y_val in wit["witness_y_ne_nonzero"]:
        yv = float(y_val)
        assert yv >= 0.0
        y_ne[int(k_idx)] = yv
    if not enforce_ne:
        assert len(wit["witness_y_ne_nonzero"]) == 0

    all_keys = np.array(diag_k + edge_k + ne_k, dtype=np.int64)
    order = np.argsort(all_keys)
    sorted_keys = all_keys[order]
    vals = np.concatenate([np.ones(len(diag_k)), 1.0 - w_e, 1.0 + y_ne])[order]
    idx_mat = np.searchsorted(sorted_keys, K_mat)
    M = vals[idx_mat]
    assert np.allclose(M, M.T, atol=1e-15)
    # Verify exact full-dense eigenvalues!
    evs = np.linalg.eigvalsh(M)
    lam_max = float(evs[-1])
    lam_min = float(evs[0])
    diff = abs(lam_max - expected_ub)
    assert diff < 1e-10, f"{wit_path.name}: full dense lam_max={lam_max} vs {expected_ub}"
    return {
        "file": wit_path.name,
        "m_V": m,
        "is_exact_strong_product": is_exact_sp,
        "full_dense_lam_max": lam_max,
        "full_dense_lam_min": lam_min,
        "expected_UB": expected_ub,
        "abs_diff": diff,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def _verify_disjoint_union_theorem(d: int) -> dict[str, Any]:
    """Exhaustively verify A = (C_7^{d-1} \\ N_{d-1}[0]) ⊠ C_7 and v* = (0^{d-1}, 5)
    are induced inside BOTH H_{(0^{d-1}, 3)} and H_{(0^{d-1}, 2)} with 0 edges between A and v*,
    and v* is universal in B = N_{d-1}[0] x {5}.
    """
    n = 7
    grid = np.indices((n,) * d, dtype=np.int8).reshape(d, -1).T
    d_pre = np.minimum(grid[:, :-1], n - grid[:, :-1])
    in_n0_pre = np.all(d_pre <= 1, axis=1)
    A_set = set(tuple(int(x) for x in row) for row in grid[~in_n0_pre])
    B_set = set(tuple(int(x) for x in row) for row in grid[in_n0_pre & (grid[:, -1] == 5)])
    v_star = (0,) * (d - 1) + (5,)
    assert v_star in B_set
    assert len(B_set) == 3 ** (d - 1)
    assert len(A_set & B_set) == 0

    out = {}
    for u_last in (3, 2):
        u = (0,) * (d - 1) + (u_last,)
        da = np.abs(grid - np.array(u, dtype=np.int8))
        da = np.minimum(da, n - da)
        d0 = np.minimum(grid, n - grid)
        keep = (~np.all(d0 <= 1, axis=1)) & (~np.all(da <= 1, axis=1))
        V = set(tuple(int(x) for x in row) for row in grid[keep])
        assert A_set <= V and B_set <= V
        # For u_last == 3, verify V == A_set U B_set exactly!
        if u_last == 3:
            assert V == (A_set | B_set)
        # Verify 0 edges between A_set and v_star (the isolated vertex in A ⊔ {v_star})!
        edges_A_vstar = 0
        for a in A_set:
            if is_adj_cn_tuple(a, v_star, n):
                edges_A_vstar += 1
        assert edges_A_vstar == 0
        # Diagnostically count edges between A_set and the boundary of B_set (expected > 0 for dist-1 boundary points)
        full_ab_edges = None
        if d <= 3:
            full_ab_edges = 0
            for a in A_set:
                for b in B_set:
                    if is_adj_cn_tuple(a, b, n):
                        full_ab_edges += 1
        # Verify v_star is universal in B_set
        for b in B_set:
            if b != v_star:
                assert is_adj_cn_tuple(b, v_star, n)
        out[f"u_last={u_last}"] = {
            "m_V": len(V),
            "len_A": len(A_set),
            "len_B": len(B_set),
            "exact_union_A_B": (V == (A_set | B_set)),
            "edges_A_to_vstar": edges_A_vstar,
            "full_edges_A_to_B_diagnostic": full_ab_edges,
            "vstar_universal_in_B": True,
        }
    return out


def audit_alpha_schrijver_d5() -> dict[str, Any]:
    t0 = time.perf_counter()
    team_dir = CHUNK13_DIR / "alpha_schrijver_d5"
    sha = sha256_file(team_dir / "results.json")
    assert sha == EXPECTED_ALPHA_SCHRIJVER_SHA256, f"SHA mismatch: {sha}"
    res = load_strict_json(team_dir / "results.json")

    # Disjoint-union theorem for d=2,3,4
    du_checks = {f"d={d}": _verify_disjoint_union_theorem(d) for d in (2, 3, 4)}

    # Check exact C_7^5 constants & |V| counts
    v7_5_m2 = VT_C7 ** 5 - 2.0
    assert abs(v7_5_m2 - res["constants"]["theta_C7_pow5_minus_2"]) < 1e-12
    assert abs(v7_5_m2 - 399.9426585010709232) < 1e-12

    # Verify C_7^5 |V| counts independently
    n, d = 7, 5
    grid = np.indices((n,) * d, dtype=np.int8).reshape(d, -1).T
    d0 = np.minimum(grid, n - grid)
    not_n0 = ~np.all(d0 <= 1, axis=1)
    v_counts = {}
    for label, anc_tail in [
        ("00003", [(0, 0, 0, 0, 3)]),
        ("00002", [(0, 0, 0, 0, 2)]),
        ("33333", [(3, 3, 3, 3, 3)]),
        ("22222", [(2, 2, 2, 2, 2)]),
        ("00002_00005", [(0, 0, 0, 0, 2), (0, 0, 0, 0, 5)]),
    ]:
        keep = not_n0.copy()
        for a in anc_tail:
            da = np.abs(grid - np.array(a, dtype=np.int8))
            da = np.minimum(da, n - da)
            keep &= ~np.all(da <= 1, axis=1)
        v_counts[label] = int(np.sum(keep))
    assert v_counts == {"00003": 16321, "00002": 16402, "33333": 16321, "22222": 16322, "00002_00005": 16240}

    # Independent B_4 x Z_2 Artin-Wedderburn verification of C_7^5 00003 & 00002 raw dual witnesses!
    g0_b4, irr_b4 = _b4_group_and_irreps()
    c75_checks = []
    for tag, u_vec, field, enf in [
        ("00003", (0, 0, 0, 0, 3), "theta", False),
        ("00003", (0, 0, 0, 0, 3), "thetap", True),
        ("00002", (0, 0, 0, 0, 2), "theta", False),
        ("00002", (0, 0, 0, 0, 2), "thetap", True),
    ]:
        rec = res["goal_a_C7_5_2step"][tag]
        wfn = rec[f"{field}_UB_witness"]
        exp_ub = float(rec[f"{field}_UB"])
        ck = _indep_verify_b4z2_dual(7, u_vec, team_dir / wfn, g0_b4, irr_b4, exp_ub, enf)
        assert ck["lam_max"] < v7_5_m2, f"{tag} {field} did not beat v7^5-2!"
        c75_checks.append({"tag": tag, "mode": field, **ck})

    # FULL DENSE eigvalsh verification of C_5^5 00002 (24*sqrt(5)) & 22222 (25*sqrt(5)-2)
    c55_checks = []
    c5_00002_exact = 24.0 * math.sqrt(5.0)
    c5_22222_exact = 25.0 * math.sqrt(5.0) - 2.0
    for tag, u_vec, gkind, ex_tgt in [
        ("00002", (0, 0, 0, 0, 2), "B4xZ2", c5_00002_exact),
        ("22222", (2, 2, 2, 2, 2), "S5xZ2", c5_22222_exact),
    ]:
        rec = res["goal_b_C5_5_calibration"][tag]
        for field, enf in (("theta", False), ("thetap", True)):
            wfn = rec["witnesses"][f"{field}_UB"]
            exp_ub = float(rec[f"{field}_UB"])
            ck = _full_dense_verify_c55(u_vec, team_dir / wfn, exp_ub, enf, gkind)
            # Bracket check: exact_target <= full_dense_lam_max!
            assert ex_tgt <= ck["full_dense_lam_max"] + 1e-10
            c55_checks.append({"tag": tag, "mode": field, "exact_target": ex_tgt, **ck})

    return {
        "pass": True,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "results_json_sha256": sha,
        "disjoint_union_theorem": du_checks,
        "c7_5_vertex_counts": v_counts,
        "v7_pow5_minus_2": v7_5_m2,
        "c7_5_independent_aw_dual_checks": c75_checks,
        "c5_5_full_dense_eigvalsh_checks": c55_checks,
    }


# =============================================================================
# 4. Team alpha_d6_anew_4layer Independent Audit
# =============================================================================

def _verify_c73_is(verts: list[tuple[int, int, int]]) -> None:
    assert len(verts) == len(set(verts))
    for i in range(len(verts)):
        a = verts[i]
        for c in a:
            assert 0 <= c < 7
        for j in range(i + 1, len(verts)):
            assert not is_adj_cn_tuple(a, verts[j], 7), f"Edge {a} - {verts[j]}"


def _canon_40_orb(dx: int, dy: int, dz: int) -> tuple[int, int, int]:
    a = min(dx, (7 - dx) % 7)
    b = min(dy, (7 - dy) % 7)
    c = min(dz, (7 - dz) % 7)
    if b > c:
        b, c = c, b
    return (a, b, c)


def _canon_8_orb(dy: int, dz: int) -> tuple[int, int]:
    b = min(dy, (7 - dy) % 7)
    c = min(dz, (7 - dz) % 7)
    if b > c:
        b, c = c, b
    return (b, c)


def audit_alpha_d6_anew_4layer() -> dict[str, Any]:
    t0 = time.perf_counter()
    team_dir = CHUNK13_DIR / "alpha_d6_anew_4layer"
    res = load_strict_json(team_dir / "results.json")
    aud_t4 = load_strict_json(team_dir / "audit_t4_cond03.json")

    # (a) Inspect read-only chunk8 k31_profiles.py lines 152-156 confirming missing (a,b)<->(b,a) averaging
    k31_lines = READONLY_K31_PROFILES.read_text(encoding="utf-8").splitlines()
    snippet = "\n".join(k31_lines[151:157])
    assert "t1 = (a, min(b, dz), max(b, dz))" in snippet and "t2 =" not in snippet, (
        f"Unexpected chunk8 E2_01 snippet:\n{snippet}"
    )

    # Construct valid 0-edge (0,0,0,0,5,0,10) 15-IS of C_7^3!
    # Layers 4 and 6 are at distance 2 in C_7, so ANY 5-IS in layer 4 + ANY 10-IS in layer 6 has 0 edges!
    sets10 = _enum_c72_10is()
    s10 = sets10[0]
    s5 = s10[:5]  # any 5-subset of an IS is a valid 5-IS!
    k15_verts = [(4, v // 7, v % 7) for v in s5] + [(6, v // 7, v % 7) for v in s10]
    assert len(k15_verts) == 15
    _verify_c73_is(k15_verts)
    prof_k15 = [sum(1 for x, _, _ in k15_verts if x == t) for t in range(7)]
    assert prof_k15 == [0, 0, 0, 0, 5, 0, 10], f"Unexpected profile {prof_k15}"

    # Verify E2_01 bug vs E2_01_sym directly on seed_C7_d3_M33.txt AND k15_00005010!
    seed_m33 = [tuple(int(x) for x in line.split()) for line in SEED_M33_PATH.read_text().splitlines() if line.strip()]
    assert len(seed_m33) == 33
    _verify_c73_is(seed_m33)

    # Build ALL 40 Z_2 x D_4 orbits (35 diag+non-edge + 5 edge orbits set to 0) and 8 D_4 diag+non-edge 2D orbits
    orbs40 = sorted({_canon_40_orb(dx, dy, dz) for dx in range(7) for dy in range(7) for dz in range(7)})
    orb40_idx = {o: i for i, o in enumerate(orbs40)}
    mult40 = np.zeros(len(orbs40), dtype=float)
    for dx in range(7):
        for dy in range(7):
            for dz in range(7):
                c = _canon_40_orb(dx, dy, dz)
                mult40[orb40_idx[c]] += 1.0
    assert len(orbs40) == 40

    orbs8 = sorted({_canon_8_orb(dy, dz) for dy in range(7) for dz in range(7) if not (dy in (0, 1, 6) and dz in (0, 1, 6)) or (dy == 0 and dz == 0)})
    orb8_idx = {o: i for i, o in enumerate(orbs8)}
    mult8 = np.zeros(len(orbs8), dtype=float)
    for dy in range(7):
        for dz in range(7):
            c = _canon_8_orb(dy, dz)
            if c in orb8_idx:
                mult8[orb8_idx[c]] += 1.0
    assert len(orbs8) == 8

    # Construct E2_01_orig (buggy: no swap) vs E2_01_sym (fixed: average (a,b) and (b,a))
    E2_01_orig = np.zeros((8, 40), dtype=float)
    E2_01_sym = np.zeros((8, 40), dtype=float)
    for oi2, (a, b) in enumerate(orbs8):
        for dz in (0, 1):
            t1 = _canon_40_orb(a, b, dz)
            i1 = orb40_idx[t1]
            E2_01_orig[oi2, i1] += 2.0 / (343.0 * mult40[i1])
            t2 = _canon_40_orb(b, a, dz)
            i2 = orb40_idx[t2]
            E2_01_sym[oi2, i1] += 1.0 / (343.0 * mult40[i1])
            E2_01_sym[oi2, i2] += 1.0 / (343.0 * mult40[i2])

    def eval_e201(verts: list[tuple[int, int, int]]) -> dict[str, float]:
        n40 = np.zeros(40, dtype=float)
        for u in verts:
            for v in verts:
                dx = (v[0] - u[0]) % 7
                dy = (v[1] - u[1]) % 7
                dz = (v[2] - u[2]) % 7
                n40[orb40_idx[_canon_40_orb(dx, dy, dz)]] += 1.0
        # Direct D_4-symmetrized target: average axis-(0,1) and axis-(0,2) slices since n40 averages (dy <-> dz)!
        target = np.zeros(8, dtype=float)
        for t in range(7):
            sl01 = [p for p in verts if p[2] in (t, (t + 1) % 7)]
            for u in sl01:
                for v in sl01:
                    c = _canon_8_orb((v[0] - u[0]) % 7, (v[1] - u[1]) % 7)
                    target[orb8_idx[c]] += 0.5
            sl02 = [p for p in verts if p[1] in (t, (t + 1) % 7)]
            for u in sl02:
                for v in sl02:
                    c = _canon_8_orb((v[0] - u[0]) % 7, (v[2] - u[2]) % 7)
                    target[orb8_idx[c]] += 0.5
        target /= (7.0 * 49.0 * mult8)
        return {
            "e01_sym_err": float(np.max(np.abs(E2_01_sym @ n40 - target))),
            "e01_orig_err": float(np.max(np.abs(E2_01_orig @ n40 - target))),
        }

    e201_m33 = eval_e201(seed_m33)
    e201_k15 = eval_e201(k15_verts)
    assert e201_m33["e01_sym_err"] <= 1e-14
    assert e201_k15["e01_sym_err"] <= 1e-14 and e201_k15["e01_orig_err"] > 1e-2

    # Verify all 7 saved audit entries in results.json
    pwa = res["e2_01_sym_bug_fix"]["per_witness_audit"]
    assert len(pwa) == 7
    for wn, wv in pwa.items():
        assert wv["e01_sym_err"] <= 1e-14, f"{wn}: {wv['e01_sym_err']}"
        assert wv["e01_orig_err"] > 1e-3, f"{wn}: {wv['e01_orig_err']}"

    # (b) Independently verify k=15 (3,276) and k=16 (4,116) D_7-canonical profile counts!
    def count_d7_profiles(k_tot: int) -> tuple[int, int]:
        profs = set()
        lp_keys = set()

        def d7_canon(t):
            best = t
            for s in range(7):
                best = min(
                    best,
                    tuple(t[(i + s) % 7] for i in range(7)),
                    tuple(t[(s - i) % 7] for i in range(7)),
                )
            return best

        def rec(idx, rem, cur):
            if idx == 6:
                if 0 <= rem <= 10 and rem + cur[5] <= 10 and rem + cur[0] <= 10:
                    cur.append(rem)
                    ct = d7_canon(tuple(cur))
                    if ct not in profs:
                        profs.add(ct)
                        s2 = sum(x * x for x in ct)
                        a1 = sum(ct[i] * ct[(i + 1) % 7] for i in range(7))
                        a2 = sum(ct[i] * ct[(i + 2) % 7] for i in range(7))
                        a3 = sum(ct[i] * ct[(i + 3) % 7] for i in range(7))
                        dp = tuple(sorted((ct[i], ct[(i + 1) % 7]) for i in range(7)))
                        ds = tuple(sorted(ct[i] + ct[(i + 1) % 7] for i in range(7)))
                        lp_keys.add((s2, a1, a2, a3, dp, ds))
                    cur.pop()
                return
            hi = min(rem, 10 - cur[idx - 1]) if idx > 0 else min(rem, 10)
            for v in range(hi + 1):
                cur.append(v)
                rec(idx + 1, rem - v, cur)
                cur.pop()

        rec(0, k_tot, [])
        return len(profs), len(lp_keys)

    c15, k15_keys = count_d7_profiles(15)
    c16, k16_keys = count_d7_profiles(16)
    assert c15 == 3276, f"k=15 count={c15}"
    assert c16 == 4116, f"k=16 count={c16}"

    # (c) Verify all 10 required residual fields on t4_cond03 SDP blocks + c12 reference
    req_fields = (
        "dual_UB_proj", "stat_z_l1", "stat_lam_inf", "stat_n40_inf",
        "err_bnd", "RIG_UB", "minZ_raw", "miny_raw", "n_proj", "solver_status",
    )
    residual_checks = {}
    t4_blk = res["attack2_t4_cond03_4layer"]["k15_pure_tc_t4cond03"]
    for name, blk in [
        ("t4_cond03.final", t4_blk["final"]),
        ("t4_cond03.best_strict_rig", t4_blk["best_strict_rig"]),
        ("c12_a_pure_t3a0_e02", res["benders_c12_cut_receipt"]["c12_a_pure_t3a0_e02"]),
    ]:
        missing = [f for f in req_fields if f not in blk]
        assert not missing, f"{name} missing fields {missing}"
        assert float(blk["minZ_raw"]) > 0.0
        assert float(blk["miny_raw"]) > 0.0
        assert int(blk["n_proj"]) == 0
        rig_diff = abs(float(blk["RIG_UB"]) - (float(blk["dual_UB_proj"]) + float(blk["err_bnd"])))
        assert rig_diff <= 1e-10, f"{name} rig_diff={rig_diff}"
        residual_checks[name] = {
            "solver_status": blk["solver_status"],
            "dual_UB_proj": blk["dual_UB_proj"],
            "RIG_UB": blk["RIG_UB"],
            "rig_identity_err": rig_diff,
            "minZ_raw": blk["minZ_raw"],
            "miny_raw": blk["miny_raw"],
            "n_proj": blk["n_proj"],
        }

    # Verify audit_t4_cond03.json gates
    assert aud_t4["dp1_max_diff"] <= 1e-12
    assert aud_t4["dp2_max_diff"] <= 1e-12
    assert aud_t4["nosym_max_diff"] <= 1e-12
    assert aud_t4["pool_v5_max_viol"] <= 0.0
    for wn, wv in aud_t4["witnesses"].items():
        assert wv["map_err"] <= 1e-12 and wv["max_viol"] <= 1e-12

    # (d) Independent t4_cond03 15D coordinate map on seed_C7_d3_M33.txt (33-IS, 0 edges)!
    # Conditioned on {(x,y,z), (x+3,y,z)} subseteq I_w (avg over all 6 axis-oriented dist-3 directions):
    #   p_03 = n_2 / (6*k), q_03[1..7] = avg over J_0', J_3', q_12[1..7] = avg over J_1, J_2!
    vset_m33 = set(seed_m33)
    k_m33 = len(seed_m33)
    # Count ordered pairs at exact distance 3 along one axis (and 0 on the other 2 axes)
    # Check both direct slab evaluation (summed over all 3 axes and 2 signs = 6 orientations)
    # AND exact B_3-averaged 3-point moments!
    p03_cnt = 0
    q03_sum = np.zeros(8, dtype=float)
    q12_sum = np.zeros(8, dtype=float)
    # For each axis ax in (0,1,2) and each vertex (x,y,z) in I, step dir in (+1, -1):
    # if u + 3*dir*e_ax in I, then slab has layers t = 0,1,2,3 at u + t*dir*e_ax + (dy,dz)
    for ax in (0, 1, 2):
        o1, o2 = [c for c in range(3) if c != ax]
        for u in seed_m33:
            for sgn in (1, -1):
                p3 = list(u)
                p3[ax] = (u[ax] + 3 * sgn) % 7
                if tuple(p3) not in vset_m33:
                    continue
                p03_cnt += 1
                # Count J_0', J_3' (t in {0,3}) and J_1, J_2 (t in {1,2})
                for t in (0, 1, 2, 3):
                    for dy in range(7):
                        for dz in range(7):
                            if dy == 0 and dz == 0:
                                continue
                            if dy in (0, 1, 6) and dz in (0, 1, 6):
                                continue
                            pt = [0, 0, 0]
                            pt[ax] = (u[ax] + t * sgn) % 7
                            pt[o1] = (u[o1] + dy) % 7
                            pt[o2] = (u[o2] + dz) % 7
                            if tuple(pt) in vset_m33:
                                oi = orb8_idx[_canon_8_orb(dy, dz)]
                                if t in (0, 3):
                                    q03_sum[oi] += 0.5
                                else:
                                    q12_sum[oi] += 0.5
    p03_m33 = p03_cnt / (6.0 * k_m33)
    # Also compute p03 from n_2 = n40[(3,0,0)] / (6*k):
    n2_m33 = sum(
        1 for u in seed_m33 for v in seed_m33
        if _canon_40_orb((v[0] - u[0]) % 7, (v[1] - u[1]) % 7, (v[2] - u[2]) % 7) == (3, 0, 0)
    )
    p03_from_n2 = n2_m33 / (6.0 * k_m33)
    assert abs(p03_m33 - p03_from_n2) <= 1e-15
    q03_m33 = q03_sum / (6.0 * k_m33 * mult8)
    q12_m33 = q12_sum / (6.0 * k_m33 * mult8)
    # Verify basic slab inequalities: 0 <= q_{03}[o], q_{12}[o] <= p03 (since U_0 has no 0,0!)
    assert np.all(q03_m33 >= 0.0) and np.all(q03_m33 <= p03_m33 + 1e-15)
    assert np.all(q12_m33 >= 0.0) and np.all(q12_m33 <= p03_m33 + 1e-15)
    # Verify layer-size sum bounds: sum_o mult8[o]*q03[o] <= 9*p03 (since max IS in U_0 <= 9)
    avg_J03 = float(np.sum(mult8 * q03_m33) / p03_m33) if p03_m33 > 0 else 0.0
    avg_J12 = float(np.sum(mult8 * q12_m33) / p03_m33) if p03_m33 > 0 else 0.0
    assert avg_J03 <= 9.0 + 1e-12 and avg_J12 <= 9.0 + 1e-12

    return {
        "pass": True,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "chunk8_e2_01_missing_sym_confirmed": True,
        "e2_01_m33": e201_m33,
        "e2_01_k15_00005010": {"profile": prof_k15, "zero_edges": True, **e201_k15},
        "e2_01_7_witness_audit_ok": True,
        "d7_profile_counts": {"k15": c15, "k15_unique_keys": k15_keys, "k16": c16, "k16_unique_keys": k16_keys},
        "residual_checks": residual_checks,
        "audit_t4_cond03_gates_ok": True,
        "t4_cond03_map_on_seed_M33": {
            "p03_cnt": p03_cnt,
            "p03": p03_m33,
            "p03_n2_diff": abs(p03_m33 - p03_from_n2),
            "avg_J0_J3_prime": avg_J03,
            "avg_J1_J2": avg_J12,
        },
        "note_final_solver_status": t4_blk["final"]["solver_status"],
        "note_best_strict_rig_status": t4_blk["best_strict_rig"]["solver_status"],
    }


# =============================================================================
# 5. Team beta_asym_chain Independent Audit
# =============================================================================

def _find_cohom_backtrack(A: np.ndarray, B: np.ndarray) -> tuple[bool, list[int] | None]:
    """Exact backtracking search for a co-homomorphism f: A -> B (i.e. homomorphism A_bar -> B_bar).
    Equivalently: A <= B iff exists f: V(A)->V(B) such that non-edge in A => non-edge in B,
    i.e. f(u) == f(v) or edge(f(u), f(v)) in B => edge(u, v) in A!
    Wait: in strong-product Shannon capacity order, G <= H iff exists homomorphism G_bar -> H_bar
    (so co-homomorphism: non-edge(u, v) in G => non-edge(f(u), f(v)) in H, and f(u) != f(v) for non-adjacent u, v)!
    """
    nA, nB = A.shape[0], B.shape[0]
    A_ne = [tuple(j for j in range(nA) if j != i and A[i, j] == 0) for i in range(nA)]
    B_ne_set = [set(j for j in range(nB) if j != i and B[i, j] == 0) for i in range(nB)]
    # Order vertices of A by highest non-edge degree (most constrained first)
    order = sorted(range(nA), key=lambda i: -len(A_ne[i]))
    assign = [-1] * nA
    doms = [set(range(nB)) for _ in range(nA)]

    def bt(step: int) -> bool:
        if step == nA:
            return True
        # Pick unassigned vertex with smallest domain
        u = min((v for v in order if assign[v] == -1), key=lambda v: len(doms[v]))
        for c in sorted(doms[u]):
            assign[u] = c
            saved = []
            ok = True
            for w in A_ne[u]:
                if assign[w] == -1:
                    nd = doms[w] & B_ne_set[c]
                    if not nd:
                        ok = False
                        break
                    if len(nd) != len(doms[w]):
                        saved.append((w, doms[w]))
                        doms[w] = nd
                else:
                    if assign[w] not in B_ne_set[c]:
                        ok = False
                        break
            if ok and bt(step + 1):
                return True
            for w, old in saved:
                doms[w] = old
            assign[u] = -1
        return False

    if bt(0):
        # Independently verify: for all u != v with A[u,v]==0, f(u) != f(v) and B[f(u), f(v)] == 0!
        for u in range(nA):
            for v in range(u + 1, nA):
                if A[u, v] == 0:
                    assert assign[u] != assign[v] and B[assign[u], assign[v]] == 0
        return True, list(assign)
    return False, None


def _verify_zero_edges_c74_cb7(verts: list[int]) -> None:
    assert len(verts) == len(set(verts))
    for i in range(len(verts)):
        u = verts[i]
        assert 0 <= u < 16807
        c1, w1 = divmod(u, 7)
        x1, rem = divmod(c1, 343)
        y1, rem = divmod(rem, 49)
        z1, t1 = divmod(rem, 7)
        for j in range(i + 1, len(verts)):
            v = verts[j]
            c2, w2 = divmod(v, 7)
            x2, rem2 = divmod(c2, 343)
            y2, rem2 = divmod(rem2, 49)
            z2, t2 = divmod(rem2, 7)
            assert not (
                cn_closed_adj(x1, x2, 7)
                and cn_closed_adj(y1, y2, 7)
                and cn_closed_adj(z1, z2, 7)
                and cn_closed_adj(t1, t2, 7)
                and cn_bar_closed_adj(w1, w2, 7)
            ), f"Edge {u}-{v}!"


def _rank_lovasz_primal(A: np.ndarray, r: int, seed: int = 42, n_starts: int = 8) -> float:
    """Rank-constrained Lovász primal lower bound:
      max 1^T (V^T V) 1  s.t.  tr(V^T V) = 1, (V^T V)_E = 0, V in R^{r x n}.
    """
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    rng = np.random.default_rng(seed)

    def unpack(x):
        return x.reshape(r, n)

    def obj(x):
        V = unpack(x)
        s = V.sum(axis=1)
        return -float(s @ s)

    def grad(x):
        V = unpack(x)
        s = V.sum(axis=1)
        return (-2.0 * np.broadcast_to(s[:, None], (r, n))).ravel()

    cons = [
        {"type": "eq", "fun": lambda x: float(np.sum(x * x) - 1.0)},
    ]
    for i, j in edges:
        cons.append({"type": "eq", "fun": lambda x, i=i, j=j: float(np.dot(x[i::n], x[j::n]))})

    best = -1.0
    for st in range(n_starts):
        x0 = rng.normal(size=r * n)
        x0 /= np.linalg.norm(x0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            rr = minimize(obj, x0, jac=grad, method="SLSQP", constraints=cons, options={"maxiter": 400, "ftol": 1e-11})
        V = unpack(rr.x)
        tr = float(np.sum(V * V))
        max_e = max((abs(float(np.dot(V[:, i], V[:, j]))) for i, j in edges), default=0.0)
        if abs(tr - 1.0) < 1e-6 and max_e < 1e-6:
            s = V.sum(axis=1)
            val = float(s @ s) / tr
            if val > best:
                best = val
    return best


def audit_beta_asym_chain() -> dict[str, Any]:
    t0 = time.perf_counter()
    team_dir = CHUNK13_DIR / "beta_asym_chain"
    res = load_strict_json(team_dir / "results.json")

    C5 = adj_cn(5)
    C7 = adj_cn(7)
    Cbar7 = comp_adj(C7)
    C9 = adj_cn(9)
    H1 = comp_adj(C9)
    Hbar1 = C9
    H8 = build_h8_indep()
    P6 = build_p6_indep()
    K2 = build_k2_indep()

    # (a) Exact HiGHS MILP: alpha(H_8 ⊠ Cbar_7) = 6 < 7 = alpha(C_7 ⊠ Cbar_7)
    a_h8_cb7 = exact_alpha_highs(strong_prod(H8, Cbar7))
    a_c7_cb7 = exact_alpha_highs(strong_prod(C7, Cbar7))
    assert a_h8_cb7["alpha"] == 6 and a_c7_cb7["alpha"] == 7

    # (b) Disjoint-union witnesses (verified from scratch via co-homomorphism backtracking)
    du_p6_k2, w_p6_k2 = _find_cohom_backtrack(disj_union(P6, K2), Hbar1)
    du_c5_k2, w_c5_k2 = _find_cohom_backtrack(disj_union(C5, K2), Hbar1)
    du_c5_h1, w_c5_h1 = _find_cohom_backtrack(disj_union(C5, H1), disj_union(P6, Cbar7))
    du_c7_k2, _ = _find_cohom_backtrack(disj_union(C7, K2), Hbar1)
    assert du_p6_k2 and du_c5_k2 and du_c5_h1 and (not du_c7_k2)

    # (c) Exact algebraic law |I| = 2K + a, h_D = K + (1/r0 - 3)*a along [a*5, b*2] (K = 2a + b)
    law_checks = []
    for a, b in [(19, 70), (27, 48), (30, 41), (34, 36)]:
        K = 2 * a + b
        m = [a, a, a, a, a, b, b]
        size_exp = 2 * K + a
        assert sum(m) == size_exp
        hd_exp = K + (1.0 / R0 - 3.0) * a
        cert = clarabel_hd_cb7(m)
        assert abs(cert["val"] - hd_exp) < 1e-6, (m, cert["val"], hd_exp)
        law_checks.append({"a": a, "b": b, "K": K, "size": size_exp, "h_D_analytic": hd_exp, "h_D_clarabel": cert["val"], "diff": abs(cert["val"] - hd_exp)})

    # (d) Independent 0-edge verification on ALL 15 certified_unique_profiles in C_7^4 ⊠ Cbar_7
    cups = res["part3_goal_b_d4_cb7"]["certified_unique_profiles"]
    assert len(cups) == 15
    witness_checks = []
    for rec in cups:
        verts = rec["witness"]
        assert len(verts) == rec["size"]
        _verify_zero_edges_c74_cb7(verts)
        cnt = Counter(v % 7 for v in verts)
        mv = [cnt[w] for w in range(7)]
        assert sorted(mv) == sorted(rec["m"])
        witness_checks.append({"tag": rec["tag"], "size": rec["size"], "zero_edges": True})

    # Independent CLARABEL h_D checks on |I|=231 & |I|=232
    rec_231 = [r for r in cups if r["tag"] == "tabu_from_h108_hd_h"][0]
    rec_232 = [r for r in cups if r["tag"] == "tabu_from_I232_I_I"][0]
    hd_231 = clarabel_hd_cb7(rec_231["m"])
    hd_232 = clarabel_hd_cb7(rec_232["m"])
    assert abs(hd_231["val"] - rec_231["h_D"]) < 1e-6
    assert abs(hd_232["val"] - rec_232["h_D"]) < 1e-6

    # (e) Independent rank-constrained Lovász umbrella dimension separation
    rk_c7_3 = _rank_lovasz_primal(C7, 3, seed=101, n_starts=10)
    rk_h8_3 = _rank_lovasz_primal(H8, 3, seed=202, n_starts=12)
    rk_h8_4 = _rank_lovasz_primal(H8, 4, seed=303, n_starts=10)
    vt_h8 = 3.3016943763
    assert abs(rk_c7_3 - VT_C7) < 1e-4, f"C_7 r=3 got {rk_c7_3}"
    assert rk_h8_3 < vt_h8 - 0.01, f"H_8 r=3 unexpectedly high: {rk_h8_3}"
    assert abs(rk_h8_4 - vt_h8) < 1e-3, f"H_8 r=4 got {rk_h8_4}"

    return {
        "pass": True,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "alpha_H8_x_Cbar7": a_h8_cb7["alpha"],
        "alpha_C7_x_Cbar7": a_c7_cb7["alpha"],
        "disjoint_union_witnesses": {
            "P6+K2<=Hbar1": {"holds": du_p6_k2, "witness": w_p6_k2},
            "C5+K2<=Hbar1": {"holds": du_c5_k2, "witness": w_c5_k2},
            "C5+H1<=P6+Cbar7": {"holds": du_c5_h1, "witness": w_c5_h1},
            "C7+K2<=Hbar1": {"holds": du_c7_k2},
        },
        "algebraic_law_checks": law_checks,
        "c74_cb7_witnesses_zero_edges": len(witness_checks),
        "c74_cb7_231_clarabel": {"m": rec_231["m"], "h_D": hd_231["val"], "saved_h_D": rec_231["h_D"], "diff": abs(hd_231["val"] - rec_231["h_D"])},
        "c74_cb7_232_clarabel": {"m": rec_232["m"], "h_D": hd_232["val"], "saved_h_D": rec_232["h_D"], "diff": abs(hd_232["val"] - rec_232["h_D"])},
        "rank_constrained_lovasz": {
            "C_7_r3": rk_c7_3,
            "vartheta_C7": VT_C7,
            "H_8_r3": rk_h8_3,
            "H_8_r4": rk_h8_4,
            "vartheta_H8": vt_h8,
        },
    }


def main() -> int:
    t_all = time.perf_counter()
    report: dict[str, Any] = {"chunk": 13, "verifier": "Team Gamma-Verifier (zero shared code)"}

    print("[1/5] Hygiene & isolation audit...", flush=True)
    report["hygiene"] = audit_hygiene()
    print(f"      pass={report['hygiene']['pass']} ({report['hygiene']['elapsed_s']}s)", flush=True)

    print("[2/5] Independent audit: beta_f1c_c72xk1...", flush=True)
    report["beta_f1c_c72xk1"] = audit_beta_f1c_c72xk1()
    print(f"      pass={report['beta_f1c_c72xk1']['pass']} ({report['beta_f1c_c72xk1']['elapsed_s']}s)", flush=True)

    print("[3/5] Independent audit: alpha_schrijver_d5...", flush=True)
    report["alpha_schrijver_d5"] = audit_alpha_schrijver_d5()
    print(f"      pass={report['alpha_schrijver_d5']['pass']} ({report['alpha_schrijver_d5']['elapsed_s']}s)", flush=True)

    print("[4/5] Independent audit: alpha_d6_anew_4layer...", flush=True)
    report["alpha_d6_anew_4layer"] = audit_alpha_d6_anew_4layer()
    print(f"      pass={report['alpha_d6_anew_4layer']['pass']} ({report['alpha_d6_anew_4layer']['elapsed_s']}s)", flush=True)

    print("[5/5] Independent audit: beta_asym_chain...", flush=True)
    report["beta_asym_chain"] = audit_beta_asym_chain()
    print(f"      pass={report['beta_asym_chain']['pass']} ({report['beta_asym_chain']['elapsed_s']}s)", flush=True)

    report["total_elapsed_s"] = round(time.perf_counter() - t_all, 3)
    report["overall_pass"] = all(
        report[k]["pass"]
        for k in ("hygiene", "beta_f1c_c72xk1", "alpha_schrijver_d5", "alpha_d6_anew_4layer", "beta_asym_chain")
    )
    out_path = GAMMA_DIR / "gamma_chunk13_report.json"
    out_path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\nWrote {out_path} (overall_pass={report['overall_pass']}, total={report['total_elapsed_s']}s)", flush=True)
    return 0 if report["overall_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
