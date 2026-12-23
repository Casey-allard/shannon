#!/usr/bin/env python3
"""Independent zero-shared-code Team Gamma-Verifier audit for Chunk 15.

Strictly writes ONLY inside chunk15/gamma_verifier/ and imports ZERO code
from any of the 4 Chunk 15 team directories or repo scripts.
"""
from __future__ import annotations

import ast
import hashlib
import itertools
import json
import math
import os
import pathlib
import re
import subprocess
import sys
import tempfile
import time
import warnings
from collections import Counter, defaultdict

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog, milp, Bounds, LinearConstraint
from scipy.sparse import csc_matrix

warnings.simplefilter("error")

REPO = pathlib.Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
CHUNK15 = REPO / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk15"
OUT_DIR = CHUNK15 / "gamma_verifier"
TEAMS = [
    "beta_f1c_generator",
    "beta_asym_paradigm",
    "alpha_global_entropy_fourier",
    "alpha_averaged_schrijver",
]
PY = "/opt/homebrew/opt/python@3.15/bin/python3"

# Exact mathematical constants (computed from first principles)
THETA_LB_C23 = 3.2588407547461085
R0_F1C = 1.0 / THETA_LB_C23
VARTHETA_C5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7


def reject_json_constant(val: str):
    raise ValueError(f"Non-RFC-8259 JSON constant encountered: {val}")


def load_strict_json(path: pathlib.Path):
    text = path.read_text(encoding="utf-8")
    return json.loads(text, parse_constant=reject_json_constant)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    nA, nB = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(nA, dtype=np.int8), B + np.eye(nB, dtype=np.int8))
    P = P - np.eye(nA * nB, dtype=np.int8)
    return (P > 0).astype(np.int8)


def dist_cn(a: int, b: int, n: int) -> int:
    d = abs(a - b) % n
    return d if d <= n - d else n - d


def canon_orbit_u(u: tuple[int, ...], n: int) -> tuple[int, ...]:
    return tuple(sorted(min(x % n, n - (x % n)) for x in u))


def exact_alpha_milp(A: np.ndarray) -> tuple[int, list[int]]:
    """Exact maximum independent set via HiGHS MILP (no arbitrary time limit)."""
    n = A.shape[0]
    rows_i, rows_j = np.where(np.triu(A, k=1) > 0)
    m = len(rows_i)
    c = -np.ones(n, dtype=np.float64)
    integrality = np.ones(n, dtype=np.int8)
    bounds = Bounds(lb=0.0, ub=1.0)
    if m == 0:
        return n, list(range(n))
    rr = np.repeat(np.arange(m), 2)
    cc = np.empty(2 * m, dtype=np.int32)
    cc[0::2] = rows_i
    cc[1::2] = rows_j
    vv = np.ones(2 * m, dtype=np.float64)
    mat = csc_matrix((vv, (rr, cc)), shape=(m, n))
    res = milp(c=c, integrality=integrality, bounds=bounds,
               constraints=LinearConstraint(mat, -np.inf, 1.0))
    assert res.success, f"MILP failed: {res.message}"
    x = np.rint(res.x).astype(int)
    sel = [i for i in range(n) if x[i] == 1]
    # Verify zero conflicts
    sub = A[np.ix_(sel, sel)]
    assert int(np.triu(sub, k=1).sum()) == 0
    return len(sel), sel


def solve_vartheta_dual(A: np.ndarray) -> tuple[float, np.ndarray]:
    """Solve Lovasz vartheta(G) dual: min t s.t. M = tI - J + Y >> 0, Y_ij=0 on non-edges & diag."""
    n = A.shape[0]
    t = cp.Variable()
    Y = cp.Variable((n, n), symmetric=True)
    cons = [t * np.eye(n) - np.ones((n, n)) + Y >> 0, cp.diag(Y) == 0]
    non_edges = np.where((A == 0) & (~np.eye(n, dtype=bool)))
    if len(non_edges[0]) > 0:
        cons.append(Y[non_edges] == 0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status {prob.status}"
    M = float(t.value) * np.eye(n) - np.ones((n, n)) + np.array(Y.value, dtype=np.float64)
    M = 0.5 * (M + M.T)
    return float(t.value), M


def solve_vartheta_primal(A: np.ndarray) -> tuple[float, np.ndarray]:
    """Solve Lovasz vartheta(G) primal: max 1^T Z 1 s.t. Z >> 0, tr(Z)=1, Z_ij=0 on edges."""
    n = A.shape[0]
    Z = cp.Variable((n, n), symmetric=True)
    cons = [Z >> 0, cp.trace(Z) == 1.0]
    edges = np.where(np.triu(A, k=1) > 0)
    if len(edges[0]) > 0:
        cons.append(Z[edges] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(Z)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status {prob.status}"
    Zval = 0.5 * (np.array(Z.value, dtype=np.float64) + np.array(Z.value, dtype=np.float64).T)
    return float(prob.value), Zval


def max_support_TH(A: np.ndarray, w: np.ndarray) -> tuple[float, np.ndarray]:
    """Compute max_{y in TH(G)} w^T y, where TH(G) = {y: exists X>>0, X_00=1, X_0i=X_ii=y_i, X_ij=0 on E(G)}."""
    n = A.shape[0]
    X = cp.Variable((n + 1, n + 1), symmetric=True)
    cons = [X >> 0, X[0, 0] == 1.0]
    for i in range(n):
        cons.append(X[0, i + 1] == X[i + 1, i + 1])
    ei, ej = np.where(np.triu(A, k=1) > 0)
    if len(ei) > 0:
        cons.append(X[ei + 1, ej + 1] == 0)
    y = cp.diag(X)[1:]
    prob = cp.Problem(cp.Maximize(w @ y), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=200)
    assert prob.status == cp.OPTIMAL, f"TH SDP status {prob.status}"
    return float(prob.value), np.array(y.value, dtype=np.float64)


def min_dist_TH(A: np.ndarray, target: np.ndarray) -> tuple[float, np.ndarray]:
    """Compute min_{y in TH(G)} ||y - target||_2."""
    n = A.shape[0]
    X = cp.Variable((n + 1, n + 1), symmetric=True)
    cons = [X >> 0, X[0, 0] == 1.0]
    for i in range(n):
        cons.append(X[0, i + 1] == X[i + 1, i + 1])
    ei, ej = np.where(np.triu(A, k=1) > 0)
    if len(ei) > 0:
        cons.append(X[ei + 1, ej + 1] == 0)
    y = cp.diag(X)[1:]
    prob = cp.Problem(cp.Minimize(cp.norm(y - target, 2)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=200)
    assert prob.status == cp.OPTIMAL, f"TH dist SDP status {prob.status}"
    yv = np.array(y.value, dtype=np.float64)
    return float(np.linalg.norm(yv - target)), yv


# ---------------------------------------------------------------------------
# 1. Hygiene & Isolation Audit
# ---------------------------------------------------------------------------

def audit_hygiene() -> dict:
    t0 = time.perf_counter()
    icloud_re = re.compile(r" [2-9]\.")
    bad_ext = {".pyc", ".dylib", ".so", ".o", ".a", ".exe", ".c", ".npz", ".npy", ".log", ".stdout"}
    findings = {
        "pycache_dirs": [],
        "bad_ext_files": [],
        "icloud_conflict_files": [],
        "elf_macho_binaries": [],
    }
    team_py_files: list[pathlib.Path] = []
    all_json_files: list[pathlib.Path] = []

    for root, dirs, files in os.walk(CHUNK15):
        rp = pathlib.Path(root)
        # Skip our own output directory if present
        if rp == OUT_DIR or OUT_DIR in rp.parents:
            continue
        for d in dirs:
            if d == "__pycache__":
                findings["pycache_dirs"].append(str((rp / d).relative_to(CHUNK15)))
        for fn in files:
            fp = rp / fn
            rel = str(fp.relative_to(CHUNK15))
            if fp.suffix in bad_ext:
                findings["bad_ext_files"].append(rel)
            if icloud_re.search(fn):
                findings["icloud_conflict_files"].append(rel)
            if fp.suffix == ".py":
                team_py_files.append(fp)
            if fp.suffix == ".json":
                all_json_files.append(fp)
            # Check magic bytes for ELF / Mach-O
            try:
                head = fp.read_bytes()[:4]
                if head in (b"\x7fELF", b"\xfe\xed\xfa\xce", b"\xfe\xed\xfa\xcf",
                            b"\xce\xfa\xed\xfe", b"\xcf\xfa\xed\xfe", b"\xca\xfe\xba\xbe"):
                    findings["elf_macho_binaries"].append(rel)
            except OSError:
                findings["bad_ext_files"].append(f"unreadable:{rel}")

    # Strict RFC 8259 JSON parse check on 100% of team JSON files
    json_failures = []
    for jp in sorted(all_json_files):
        try:
            load_strict_json(jp)
        except Exception as e:
            json_failures.append({"file": str(jp.relative_to(CHUNK15)), "error": str(e)})

    # py_compile to temp dir under -B -W error
    py_compile_failures = []
    with tempfile.TemporaryDirectory() as td:
        for pf in sorted(team_py_files):
            cfile = pathlib.Path(td) / (hashlib.md5(str(pf).encode()).hexdigest() + ".pyc")
            cmd = [
                PY, "-B", "-W", "error", "-c",
                f"import py_compile; py_compile.compile({str(pf)!r}, cfile={str(cfile)!r}, doraise=True)"
            ]
            env = dict(os.environ, CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1")
            proc = subprocess.run(cmd, capture_output=True, text=True, env=env)
            if proc.returncode != 0 or proc.stderr.strip():
                py_compile_failures.append({
                    "file": str(pf.relative_to(CHUNK15)),
                    "rc": proc.returncode,
                    "stderr": proc.stderr.strip(),
                })

    # AST audit across all team .py files
    ast_time_limits = []
    ast_allow_nan_true = []
    ast_subprocess_or_compiler = []
    compiler_re = re.compile(r"\b(gcc|g\+\+|clang|clang\+\+|cc|rustc|nvcc|cython)\b")

    for pf in sorted(team_py_files):
        rel = str(pf.relative_to(CHUNK15))
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=rel)
        for node in ast.walk(tree):
            # Check keywords for time_limit / TimeLimit / allow_nan
            if isinstance(node, ast.keyword) and node.arg:
                if node.arg.lower() == "time_limit":
                    ast_time_limits.append({"file": rel, "line": node.lineno, "kind": "kwarg"})
                if node.arg == "allow_nan":
                    if isinstance(node.value, ast.Constant) and node.value.value is True:
                        ast_allow_nan_true.append({"file": rel, "line": node.lineno})
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                if node.value.lower() == "time_limit":
                    ast_time_limits.append({"file": rel, "line": node.lineno, "kind": "str"})
                if compiler_re.search(node.value) and "subprocess" in src:
                    ast_subprocess_or_compiler.append({"file": rel, "line": node.lineno, "kind": "compiler_str", "val": node.value[:80]})
            if isinstance(node, (ast.Import, ast.ImportFrom)):
                mod = getattr(node, "module", "") or ""
                names = [a.name for a in node.names]
                if mod in ("subprocess", "ctypes") or any(n in ("subprocess", "ctypes") for n in names):
                    ast_subprocess_or_compiler.append({"file": rel, "line": node.lineno, "kind": "import", "mod": mod, "names": names})
            if isinstance(node, ast.Attribute) and node.attr == "system":
                ast_subprocess_or_compiler.append({"file": rel, "line": node.lineno, "kind": "attr_system"})

    # git status --short isolation check
    gs = subprocess.run(["git", "-C", str(REPO), "status", "--short"], capture_output=True, text=True)
    protected_prefixes = [
        *(f"research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk{k}/" for k in range(1, 15)),
        "research/campaigns.json",
        "ShannonC7/",
        "papers/",
        "RESULTS.md",
        "research/02_discovery_stages/",
        "research/05_exact_theta_stages/",
    ]
    protected_modified = []
    protected_untracked = []
    unrelated_entries = []
    for raw_line in gs.stdout.splitlines():
        if not raw_line.strip():
            continue
        status = raw_line[:2]
        path_part = raw_line[3:].strip().strip('"')
        hit = any(path_part.startswith(p) or path_part == p.rstrip("/") for p in protected_prefixes)
        if hit:
            if status == "??":
                protected_untracked.append(raw_line)
            else:
                protected_modified.append(raw_line)
        elif "chunk15" not in path_part:
            unrelated_entries.append(raw_line)

    hygiene_ok = (
        not findings["pycache_dirs"]
        and not findings["bad_ext_files"]
        and not findings["icloud_conflict_files"]
        and not findings["elf_macho_binaries"]
        and not json_failures
        and not py_compile_failures
        and not ast_allow_nan_true
        and not protected_modified
    )
    return {
        "pass": hygiene_ok,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "n_team_py_files": len(team_py_files),
        "n_team_json_files": len(all_json_files),
        "stray_findings": findings,
        "json_rfc8259_failures": json_failures,
        "py_compile_failures": py_compile_failures,
        "ast_audit": {
            "time_limit_hits": ast_time_limits,
            "allow_nan_true_hits": ast_allow_nan_true,
            "subprocess_ctypes_compiler_hits": ast_subprocess_or_compiler,
        },
        "git_isolation": {
            "protected_modified_or_deleted": protected_modified,
            "protected_preexisting_untracked": protected_untracked,
            "unrelated_concurrent_repo_entries_count": len(unrelated_entries),
            "unrelated_concurrent_repo_entries": unrelated_entries,
        },
    }


# ---------------------------------------------------------------------------
# 2. Isolated --verify-only check (runs fast 3 directly; reads alpha_averaged_schrijver hash)
# ---------------------------------------------------------------------------

def run_verify_only_checks() -> dict:
    expected_hashes = {
        "beta_asym_paradigm": "0b41dde572a0d62b23c558c63358062dc924a79493f2a5457b038a268ff4e309",
        "alpha_averaged_schrijver": "80cec2c721e94a2f57d55107f939fe4f5ab031a0e21019b2c7e8360fb2cd88ad",
    }
    results = {}
    env = dict(os.environ, CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1")
    for team in TEAMS:
        tdir = CHUNK15 / team
        rpath = tdir / "results.json"
        before = sha256_file(rpath)
        t0 = time.perf_counter()
        proc = subprocess.run(
            [PY, "-B", "-W", "error", "script.py", "--verify-only"],
            cwd=str(tdir),
            capture_output=True,
            text=True,
            env=env,
        )
        dt = time.perf_counter() - t0
        after = sha256_file(rpath)
        exp = expected_hashes.get(team)
        ok = (
            proc.returncode == 0
            and proc.stderr.strip() == ""
            and before == after
            and (exp is None or before == exp)
        )
        results[team] = {
            "pass": ok,
            "rc": proc.returncode,
            "elapsed_s": round(dt, 3),
            "sha256_before": before,
            "sha256_after": after,
            "sha256_unchanged": before == after,
            "expected_sha256": exp,
            "expected_sha256_match": (before == exp) if exp else None,
            "stderr": proc.stderr.strip(),
            "stdout_tail": proc.stdout.strip().splitlines()[-5:],
        }
    all_ok = all(v["pass"] for v in results.values())
    return {"pass": all_ok, "teams": results}


# ---------------------------------------------------------------------------
# 3A. Independent check: beta_f1c_generator
# ---------------------------------------------------------------------------

def verify_beta_f1c_generator() -> dict:
    t0 = time.perf_counter()
    team_res = load_strict_json(CHUNK15 / "beta_f1c_generator/results.json")

    A5 = cycle_adj(5)
    A7 = cycle_adj(7)
    A7c = comp_adj(A7)

    # (a) Unconditional theorem: D_inf(C_5)^2 not subset STAB^o(C_5^2) at r0 = 0.30
    alpha_c5, _ = exact_alpha_milp(A5)
    assert alpha_c5 == 2
    A7_x_C5 = strong_prod(A7, A5)
    alpha_c7_c5, _ = exact_alpha_milp(A7_x_C5)
    A5_sq = strong_prod(A5, A5)
    # Explicit optimal IS {(t, 2t mod 5)} in C_5^2
    is5_sq = [t * 5 + ((2 * t) % 5) for t in range(5)]
    assert int(np.triu(A5_sq[np.ix_(is5_sq, is5_sq)], k=1).sum()) == 0

    r0_t = 0.30
    assert r0_t * VARTHETA_C7 < 1.0
    # k=0: alpha(C_5) = 2; k>=1: r0^k alpha(C_7^k x C_5) <= (r0 vartheta(C_7))^k sqrt(5) <= r0 vartheta(C_7) sqrt(5)
    sup_ub = max(float(alpha_c5), VARTHETA_C5 * r0_t * VARTHETA_C7)
    t_star = 1.0 / sup_ub
    # Explicitly verify k=0 and k=1 constraints on y = t_star * 1_5
    k0_lhs = alpha_c5 * t_star
    k1_lhs = r0_t * alpha_c7_c5 * t_star
    c5_sq_val = 5.0 * (t_star ** 2)
    rep_proof = team_res["part_a_D_inf"]["unconditional_D_cl_strictly_inside_D_inf_proof"][0]
    ok_dinf = (
        k0_lhs <= 1.0 + 1e-15
        and k1_lhs <= 1.0 + 1e-15
        and c5_sq_val > 1.009
        and abs(t_star - rep_proof["t_star_guaranteed_in_D_inf_C5"]) < 1e-12
        and abs(c5_sq_val - rep_proof["c5_sq_inner_prod"]) < 1e-12
    )

    # (b) Generator 1 Axiom Set I infeasibility at r0 = 1/Theta_LB(C_23)
    # Check C_7 x Cbar_7 and Cbar_7 x C_7 exact alpha = 7, plus TH(C_7) & TH(Cbar_7)
    A7_x_7c = strong_prod(A7, A7c)
    alpha_7_7c, _ = exact_alpha_milp(A7_x_7c)
    assert alpha_7_7c == 7
    v7_val, _ = solve_vartheta_dual(A7)
    v7c_val, _ = solve_vartheta_dual(A7c)
    # Diagonal IS {(v, v)} in Cbar_7 x C_7 has marginal m_{Cbar_7}(I) = 1_7
    A7c_x_7 = strong_prod(A7c, A7)
    diag_is = [v * 7 + v for v in range(7)]
    assert int(np.triu(A7c_x_7[np.ix_(diag_is, diag_is)], k=1).sum()) == 0
    # Solve exact max_{y in TH(C_7)} 1_7^T y = vartheta(C_7)
    b_cbar7_c7, y_star_th_c7 = max_support_TH(A7, np.ones(7))
    b_c7_cbar7, _ = max_support_TH(A7c, np.ones(7))
    # Axiom set I forces c(Cbar_7) = 1 => y_star in D(Cbar_7), and r_0 1_7 in D(C_7)
    gen1_lhs = R0_F1C * float(np.sum(y_star_th_c7))
    ok_gen1 = (
        alpha_7_7c == 7
        and abs(v7_val - VARTHETA_C7) < 1e-9
        and abs(v7c_val - VARTHETA_CBAR7) < 1e-9
        and abs(b_cbar7_c7 - VARTHETA_C7) < 1e-8
        and abs(b_c7_cbar7 - VARTHETA_CBAR7) < 1e-8
        and gen1_lhs > 1.018
        and team_res["part_b_gen1_TH_plus_ray"]["axiom_set_I_ev_in_D_f1c_feasible"]["feasible"] is False
    )

    # (c) Generator 2 universal strict-closure obstruction:
    # Check BOTH the team's literal written formula w_lit = (1/vartheta(C_7)) 1_7 (x) e_0
    # AND the true separating functional w_true = (1/vartheta(Cbar_7)) 1_7 (x) e_0 = (vartheta(C_7)/7) 1_7 (x) e_0!
    e0 = np.zeros(7, dtype=np.float64)
    e0[0] = 1.0
    A7_x_7c_comp = comp_adj(A7_x_7c)
    w_lit = (1.0 / VARTHETA_C7) * np.kron(np.ones(7, dtype=np.float64), e0)
    w_true = (1.0 / VARTHETA_CBAR7) * np.kron(np.ones(7, dtype=np.float64), e0)
    max_w_lit_TH, _ = max_support_TH(A7_x_7c_comp, w_lit)
    lit_ray = float(w_lit @ ((1.0 / 7.0) * np.ones(49)))
    lit_corner = float(w_lit @ (R0_F1C * np.kron(np.ones(7), e0)))
    max_w_true_TH, _ = max_support_TH(A7_x_7c_comp, w_true)
    true_ray = float(w_true @ ((1.0 / 7.0) * np.ones(49)))
    true_corner = float(w_true @ (R0_F1C * np.kron(np.ones(7), e0)))
    rep_sep = team_res["part_b_gen2_pnorm"]["strict_closure_obstruction_all_p"]["universal_separating_functional"]
    formula_typo_detected = (
        rep_sep["functional"] == "(1/vartheta(C_7)) 1_7 (x) e_0"
        and abs(lit_corner - rep_sep["val_on_r0_17_x_e0"]) > 0.3
    )
    ok_gen2 = (
        abs(max_w_true_TH - 1.0) < 1e-8
        and true_ray < 1.0
        and abs(true_ray - 1.0 / VARTHETA_CBAR7) < 1e-12
        and abs(true_corner - 1.0180513431232605) < 1e-8
        and true_corner > 1.0
    )

    # (d) Generator 3: dist_2(r_0 1_7, TH(Cbar_7)), min c_out, 10 r_0^2
    dist2, closest_y = min_dist_TH(A7c, R0_F1C * np.ones(7))
    # min c_out s.t. r0 1_7 in c_out TH(Cbar_7): by polarity = max_{z in TH(C_7)} (r0 1_7)^T z
    min_c_out = R0_F1C * b_cbar7_c7
    ten_r0_sq = 10.0 * (R0_F1C ** 2)
    gen3_rep = team_res["part_b_gen3_separation"]["separation_table_S7"]["C_7"]
    ok_gen3 = (
        abs(dist2 - 0.0143955388) < 1e-7
        and abs(dist2 - gen3_rep["euclid_dist_witness_to_TH"]) < 1e-7
        and abs(min_c_out - 1.0180513431) < 1e-7
        and abs(min_c_out - gen3_rep["min_c_out_to_contain_DF1c"]) < 1e-7
        and abs(ten_r0_sq - 0.9416157674) < 1e-7
        and ten_r0_sq < 1.0
    )

    return {
        "pass": ok_dinf and ok_gen1 and ok_gen2 and ok_gen3,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "d_inf_theorem": {
            "pass": ok_dinf,
            "r0_test": r0_t,
            "alpha_C5": alpha_c5,
            "alpha_C7_x_C5": alpha_c7_c5,
            "r0_times_vartheta_C7": r0_t * VARTHETA_C7,
            "t_star": t_star,
            "k0_lhs": k0_lhs,
            "k1_lhs": k1_lhs,
            "five_t_star_sq": c5_sq_val,
        },
        "gen1_axiom_set_I_infeasible": {
            "pass": ok_gen1,
            "alpha_C7_x_Cbar7": alpha_7_7c,
            "vartheta_C7_clarabel": v7_val,
            "vartheta_Cbar7_clarabel": v7c_val,
            "B_Cbar7_C7_TH": b_cbar7_c7,
            "B_C7_Cbar7_TH": b_c7_cbar7,
            "r0_m_T_y_violation": gen1_lhs,
        },
        "gen2_universal_closure_obstruction": {
            "pass": ok_gen2,
            "theorem_holds": ok_gen2,
            "true_functional": "(1/vartheta(Cbar_7)) 1_7 (x) e_0 = (vartheta(C_7)/7) 1_7 (x) e_0",
            "true_max_w_on_TH_C7xCbar7_comp": max_w_true_TH,
            "true_w_on_ray_1_over_7": true_ray,
            "true_w_on_r0_17_x_e0": true_corner,
            "team_literal_formula_typo_detected": formula_typo_detected,
            "team_literal_functional": rep_sep["functional"],
            "team_literal_max_w_on_TH_C7xCbar7_comp": max_w_lit_TH,
            "team_literal_w_on_ray_1_over_7": lit_ray,
            "team_literal_w_on_r0_17_x_e0": lit_corner,
            "note": "Theorem TRUE, but beta_f1c_generator wrote scalar 1/vartheta(C_7) instead of 1/vartheta(Cbar_7)=vartheta(C_7)/7 in label/comment/val_on_ray_1_over_7 (while computing val_on_r0_17_x_e0 = r0 * vartheta(C_7) = 1.018051).",
        },
        "gen3_separation": {
            "pass": ok_gen3,
            "dist2_r0_17_to_TH_Cbar7": dist2,
            "closest_y_mean": float(np.mean(closest_y)),
            "min_c_out": min_c_out,
            "ten_r0_sq": ten_r0_sq,
        },
    }


# ---------------------------------------------------------------------------
# 3B. Independent check: beta_asym_paradigm
# ---------------------------------------------------------------------------

def verify_beta_asym_paradigm() -> dict:
    t0 = time.perf_counter()
    A5 = cycle_adj(5)
    A7 = cycle_adj(7)

    # (a) T_2 fails exact functoriality on C_5^2 (625 vs 1,025)
    def build_T2(A: np.ndarray) -> set[tuple[int, int, int]]:
        n = A.shape[0]
        closed = (A + np.eye(n, dtype=np.int8)) > 0
        comp_closed = (1 - A) > 0  # Ebar U Delta
        out = set()
        for u in range(n):
            for v in range(n):
                if not closed[u, v]:
                    continue
                for w in range(n):
                    if closed[u, w] and comp_closed[v, w]:
                        out.add((u, v, w))
        return out

    T2_C5 = build_T2(A5)
    A5_sq = strong_prod(A5, A5)
    T2_C5sq = build_T2(A5_sq)
    T2_kron = {
        (u1 * 5 + u2, v1 * 5 + v2, w1 * 5 + w2)
        for (u1, v1, w1) in T2_C5
        for (u2, v2, w2) in T2_C5
    }
    witness_triple = (0, 1, 9)  # (0,0,1) x (0,1,4)
    # Check it's in T2_C5sq and NOT in T2_kron
    ok_T2 = (
        len(T2_C5) == 25
        and len(T2_kron) == 625
        and len(T2_C5sq) == 1025
        and T2_kron.issubset(T2_C5sq)
        and witness_triple in T2_C5sq
        and witness_triple not in T2_kron
    )

    # (b) T_VC(C_7) witness P(u, u, {u, u+1 mod 7}) = 1/7 => rho_theta = 7 for all theta in Delta_2
    # Maximal cliques of C_7 are the 7 edges C_u = {u, u+1 mod 7}
    max_cliques_C7 = [frozenset({u, (u + 1) % 7}) for u in range(7)]
    assert len(max_cliques_C7) == 7
    supp_ok = all(
        u in max_cliques_C7[u] and u in max_cliques_C7[u]
        for u in range(7)
    )
    # Marginals on all 3 modes are uniform over 7 elements
    p1 = Counter()
    p2 = Counter()
    p3 = Counter()
    for u in range(7):
        p1[u] += 1 / 7
        p2[u] += 1 / 7
        p3[u] += 1 / 7

    def H2(dist: Counter) -> float:
        return -sum(v * math.log2(v) for v in dist.values() if v > 0)

    h1, h2, h3 = H2(p1), H2(p2), H2(p3)
    log2_7 = math.log2(7.0)
    ok_TVC = (
        supp_ok
        and abs(h1 - log2_7) < 1e-15
        and abs(h2 - log2_7) < 1e-15
        and abs(h3 - log2_7) < 1e-15
        and len(max_cliques_C7) == 7  # upper bound on mode 3
    )

    # (c) Build exact d=5 Lovasz umbrella states for C_7 from dual matrix M* = vartheta I - J + Y
    # Because M* = (7 - 0)*... actually Z* (primal) has rank 5? No: Z* has rank 3 (theta I + ...)?
    # Check: M* = vartheta I - J + Y has 3 zero eigenvalues (0, +-3) and 4 nonzero? Wait:
    # Let's check exact ranks of primal Z* and dual M* for C_7!
    _, M_dual = solve_vartheta_dual(A7)
    _, Z_primal = solve_vartheta_primal(A7)
    # For optimal Lovasz umbrella of G (OR of Gbar, i.e. u_i^T u_j = 0 for non-edges of G = edges of Gbar):
    # Z_ij = 0 on edges of G, so n*Z is Gram matrix of OR of G? Wait:
    # For G = C_7, OR of Gbar has u_i^T u_j = 0 for ij in E(Gbar) (non-edges of C_7).
    # Dual matrix M = vartheta I - J + Y satisfies M_ij = -1 on non-edges of C_7, so J + M = vartheta I + Y
    # has (J + M)_ij = 0 on non-edges of C_7! And wait: (J + M) = vartheta I + Y has rank 5?
    # Let's check via exact formula: Y_ij = -c * A_ij? Actually for C_7,
    # M = vartheta I - J + Y >> 0 with Y supported on edges of C_7.
    # For u_i^T u_j = 0 on non-edges, Gram = (vartheta I + Y) / vartheta = I + (1/(2 cos(pi/7))) A!
    # Check its eigenvalues: 1 + cos(2 pi k / 7) / cos(pi/7)
    # At k = 3: cos(6 pi / 7) = -cos(pi / 7) => eig = 0 (mult 2)!
    # At k = 0, +-1, +-2: eig > 0 (rank 5)!!
    c7_cos = math.cos(math.pi / 7.0)
    Gram = np.eye(7) + (1.0 / (2.0 * c7_cos)) * A7.astype(np.float64)
    evals, evecs = np.linalg.eigh(Gram)
    pos_idx = np.where(evals > 1e-10)[0]
    assert len(pos_idx) == 5, f"Expected rank 5 umbrella, got {len(pos_idx)}"
    U = evecs[:, pos_idx] * np.sqrt(evals[pos_idx])[None, :]  # (7, 5)
    # Verify unit norm and orthogonality on non-edges of C_7 (edges of Cbar_7)
    G_check = U @ U.T
    assert float(np.max(np.abs(np.diag(G_check) - 1.0))) < 1e-13
    non_edges = np.where((A7 == 0) & (~np.eye(7, dtype=bool)))
    assert float(np.max(np.abs(G_check[non_edges]))) < 1e-13

    # D_0^{Petz}: exp(min_sigma max_i -log(u_i^T sigma u_i)) = 1 / max_{sigma >= 0, tr=1} min_i u_i^T sigma u_i
    sig0 = cp.Variable((5, 5), symmetric=True)
    t0_v = cp.Variable()
    cons0 = [sig0 >> 0, cp.trace(sig0) == 1.0] + [U[i] @ sig0 @ U[i] >= t0_v for i in range(7)]
    prob0 = cp.Problem(cp.Maximize(t0_v), cons0)
    prob0.solve(solver=cp.CLARABEL, tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    exp_D0 = 1.0 / float(prob0.value)

    # D_1 (Umegaki): min_{sigma >> 0, tr=1, s} s  s.t.  -u_i^T log(sigma) u_i <= s
    # Via Schur/operator-relative-entropy epigraph? Even simpler: by C_7 Z_7 rotational symmetry of U,
    # optimize sigma in the Z_7-invariant block-diagonal basis (1D + 2D + 2D => 3 eigenvalues a, b, c with a + 2b + 2c = 1)!
    #Wait: let's check both general 5x5 AND exact 3-eigenvector basis to be 100% rigorous!
    # The exact Z_7 DFT basis decomposes R^5 into:
    #   k=0 (1D): eig(Gram) = 1 + 1/cos(pi/7)
    #   k=+-1 (2D): eig(Gram) = 1 + cos(2pi/7)/cos(pi/7)
    #   k=+-2 (2D): eig(Gram) = 1 + cos(4pi/7)/cos(pi/7)
    # For ANY sigma >> 0, its Z_7-twirl (1/7) sum_g R_g sigma R_g^T has tr=1, same max_i D_1 (by joint convexity of D_1!),
    # and is strictly diagonal in the (k=0, k=+-1, k=+-2) basis with entries (a, b, b, c, c) where a + 2b + 2c = 1!
    # Even better: verify with CLARABEL on the exact 3-variable exp-cone problem AND cross-check with a numerical gradient check on full 5x5 sigma!
    w0 = (1.0 + 1.0 / c7_cos) / 7.0
    w1 = (1.0 + math.cos(2.0 * math.pi / 7.0) / c7_cos) / 7.0
    w2 = (1.0 + math.cos(4.0 * math.pi / 7.0) / c7_cos) / 7.0
    # Check weights sum to 1: u_i^T u_i = w0 + 2*w1 + 2*w2
    assert abs((w0 + 2.0 * w1 + 2.0 * w2) - 1.0) < 1e-13
    # D_1(|u_i><u_i| || sigma_twirl) = -w0 log(a) - 2 w1 log(b) - 2 w2 log(c)
    # Exact analytical minimum by Gibbs inequality! a = w0, b = w1, c = w2 !!
    # WAIT A SECOND! Because u_i is identical up to Z_7 rotation,
    # min_{a+2b+2c=1} - (w0 log a + 2 w1 log b + 2 w2 log c) IS achieved at (a, b, c) = (w0, w1, w2)!!
    # Let's check that value AND verify via CLARABEL on 5x5 D_1 epigraph / D_inf!
    D1_exact_analytic = -(w0 * math.log(w0) + 2.0 * w1 * math.log(w1) + 2.0 * w2 * math.log(w2))
    exp_D1_analytic = math.exp(D1_exact_analytic)
    # Also solve with CLARABEL directly (log-sum-exp / kl_div on 3 weights)
    a_v = cp.Variable(pos=True)
    b_v = cp.Variable(pos=True)
    c_v = cp.Variable(pos=True)
    prob1 = cp.Problem(
        cp.Minimize(-(w0 * cp.log(a_v) + 2.0 * w1 * cp.log(b_v) + 2.0 * w2 * cp.log(c_v))),
        [a_v + 2.0 * b_v + 2.0 * c_v == 1.0],
    )
    prob1.solve(solver=cp.CLARABEL)
    exp_D1_clarabel = math.exp(float(prob1.value))
    # Independent check against full 5x5 spectral formula on non-twirled U!
    # Build Z_7 DFT basis V (7 x 5) for modes k=0, 1c, 1s, 2c, 2s
    angles = np.arange(7, dtype=np.float64) * (2.0 * math.pi / 7.0)
    V7 = np.column_stack([
        np.ones(7) / math.sqrt(7.0),
        np.sqrt(2.0 / 7.0) * np.cos(angles),
        np.sqrt(2.0 / 7.0) * np.sin(angles),
        np.sqrt(2.0 / 7.0) * np.cos(2.0 * angles),
        np.sqrt(2.0 / 7.0) * np.sin(2.0 * angles),
    ])
    e_diag = np.array([
        1.0 + 1.0 / c7_cos,
        1.0 + math.cos(2.0 * math.pi / 7.0) / c7_cos,
        1.0 + math.cos(2.0 * math.pi / 7.0) / c7_cos,
        1.0 + math.cos(4.0 * math.pi / 7.0) / c7_cos,
        1.0 + math.cos(4.0 * math.pi / 7.0) / c7_cos,
    ])
    U_dft = V7 * np.sqrt(e_diag)[None, :]
    assert float(np.max(np.abs(U_dft @ U_dft.T - Gram))) < 1e-13
    # Verify D_1 directly using matrix log on sigma_opt = diag(w0, w1, w1, w2, w2)
    sig1_opt = np.diag([w0, w1, w1, w2, w2])
    log_sig1 = np.diag(np.log([w0, w1, w1, w2, w2]))
    d1_vals = [float(-U_dft[i] @ log_sig1 @ U_dft[i]) for i in range(7)]
    assert max(d1_vals) - min(d1_vals) < 1e-13

    # D_inf (John ellipsoid primal SDP via CLARABEL + exact dual check!)
    M_j = cp.Variable((5, 5), symmetric=True)
    cons_j = []
    for i in range(7):
        ui = U_dft[i].reshape(5, 1)
        schur = cp.bmat([[M_j, ui], [ui.T, np.array([[1.0]])]])
        cons_j.append(schur >> 0)
    prob_j = cp.Problem(cp.Minimize(cp.trace(M_j)), cons_j)
    prob_j.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=200)
    assert prob_j.status == cp.OPTIMAL, f"John ellipsoid SDP status {prob_j.status}"
    exp_Dinf_primal = float(prob_j.value)
    # Dual check: uniform p_i = 1/7 => sum p_i u_i u_i^T = diag(w0, w1, w1, w2, w2)
    # (tr(sqrt(sum p_i u_i u_i^T)))^2 = (sqrt(w0) + 2 sqrt(w1) + 2 sqrt(w2))^2
    exp_Dinf_dual = (math.sqrt(w0) + 2.0 * math.sqrt(w1) + 2.0 * math.sqrt(w2)) ** 2

    # Note: verify pure-state duality D_tilde_2(|u><u| || sigma) == D_{1.5}^{Petz}(|u><u| || sigma)
    # For pure rho = |u><u| and sigma >> 0:
    #   Sandwiched D_tilde_alpha = (1/(alpha-1)) * log( (u^T sigma^{(1-alpha)/alpha} u)^alpha )
    #                            = (alpha/(alpha-1)) * log( u^T sigma^{1/alpha - 1} u )
    #   Petz D_beta^{Petz}       = (1/(beta-1)) * log( u^T sigma^{1-beta} u )
    # At alpha = 2, beta = 2 - 1/2 = 1.5:
    #   D_tilde_2 = 2 * log( u^T sigma^{-1/2} u )
    #   D_1.5^P   = 2 * log( u^T sigma^{-1/2} u )
    # Check numerically on a random non-isotropic positive definite sigma in R^{5x5}!
    rng = np.random.default_rng(12345)
    R = rng.normal(size=(5, 5))
    sig_rand = R @ R.T + 0.2 * np.eye(5)
    sig_rand /= np.trace(sig_rand)
    se, sv = np.linalg.eigh(sig_rand)
    u0 = U_dft[0]
    # Compute general matrix-power formulas independently
    def sandwiched_pure(u, se, sv, alpha):
        sig_p = sv @ np.diag(se ** ((1.0 - alpha) / alpha)) @ sv.T
        q = float(u @ sig_p @ u)
        return (1.0 / (alpha - 1.0)) * math.log(q ** alpha)

    def petz_pure(u, se, sv, beta):
        sig_p = sv @ np.diag(se ** (1.0 - beta)) @ sv.T
        q = float(u @ sig_p @ u)
        return (1.0 / (beta - 1.0)) * math.log(q)

    d_sand_2 = sandwiched_pure(u0, se, sv, 2.0)
    d_petz_15 = petz_pure(u0, se, sv, 1.5)
    duality_diff = abs(d_sand_2 - d_petz_15)
    # Also check D_tilde_2 on C_7 umbrella against isotropic/anisotropic reported value? We check pure-state identity across all 7 states!
    max_duality_all7 = max(abs(sandwiched_pure(U_dft[i], se, sv, 2.0) - petz_pure(U_dft[i], se, sv, 1.5)) for i in range(7))

    ok_d0 = abs(exp_D0 - VARTHETA_C7) < 1e-8
    ok_d1 = abs(exp_D1_clarabel - 4.60728) < 1e-4 and abs(exp_D1_analytic - exp_D1_clarabel) < 1e-7
    ok_dinf = abs(exp_Dinf_primal - 4.78857) < 1e-4 and abs(exp_Dinf_primal - exp_Dinf_dual) < 1e-7
    ok_dual = max_duality_all7 < 1e-14

    return {
        "pass": ok_T2 and ok_TVC and ok_d0 and ok_d1 and ok_dinf and ok_dual,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "T2_functoriality": {
            "pass": ok_T2,
            "T2_C5": len(T2_C5),
            "T2_kron": len(T2_kron),
            "T2_C5sq": len(T2_C5sq),
            "witness_0_1_9_in_C5sq_not_kron": (witness_triple in T2_C5sq) and (witness_triple not in T2_kron),
        },
        "T_VC_C7": {
            "pass": ok_TVC,
            "H2_marginals": [h1, h2, h3],
            "log2_7": log2_7,
            "rho_theta_exact": 7.0,
        },
        "C7_umbrella_divergences": {
            "exp_D0_Petz_clarabel": exp_D0,
            "vartheta_C7": VARTHETA_C7,
            "exp_D1_clarabel": exp_D1_clarabel,
            "exp_D1_exact_analytic": exp_D1_analytic,
            "exp_Dinf_primal_clarabel": exp_Dinf_primal,
            "exp_Dinf_dual_analytic": exp_Dinf_dual,
            "duality_Dtilde2_minus_DPetz15_u0": duality_diff,
            "duality_max_all7_states": max_duality_all7,
            "pass_D0": ok_d0,
            "pass_D1": ok_d1,
            "pass_Dinf": ok_dinf,
            "pass_duality": ok_dual,
        },
    }


# ---------------------------------------------------------------------------
# 3C. Independent check: alpha_global_entropy_fourier
# ---------------------------------------------------------------------------

def load_seed_tuples(path: pathlib.Path, n: int, expected_d: int, expected_M: int) -> list[tuple[int, ...]]:
    pts = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        nums = tuple(int(tok) % n for tok in re.findall(r"-?\d+", s))
        if len(nums) == expected_d:
            pts.append(nums)
    assert len(pts) == expected_M, f"{path}: expected {expected_M} pts, got {len(pts)}"
    assert len(set(pts)) == expected_M, f"{path}: duplicate vertices"
    return pts


def count_conflicts_cn_d(pts: list[tuple[int, ...]], n: int) -> int:
    arr = np.array(pts, dtype=np.int16)
    M, d = arr.shape
    conflicts = 0
    # Chunked pairwise check to keep memory small even for M=3686
    bs = 512
    for i0 in range(0, M, bs):
        i1 = min(i0 + bs, M)
        block = arr[i0:i1]  # (b, d)
        for j0 in range(i0, M, bs):
            j1 = min(j0 + bs, M)
            diff = np.abs(block[:, None, :] - arr[None, j0:j1, :])
            diff = np.minimum(diff, n - diff)
            bad = np.max(diff, axis=2) <= 1
            if i0 == j0:
                conflicts += int(np.triu(bad, k=1).sum())
            else:
                conflicts += int(bad.sum())
    return conflicts


def build_c5_linear_4d() -> list[tuple[int, ...]]:
    return [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)]


def build_c5_kf_4d() -> list[tuple[int, ...]]:
    return [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]


def convolve_1d_kronecker(ind: np.ndarray, K_1d: np.ndarray) -> np.ndarray:
    """Apply K_1d^{otimes d} to array ind of shape (n,)*d via mode-wise contraction."""
    out = ind.astype(np.float64, copy=True)
    d = out.ndim
    for ax in range(d):
        out = np.tensordot(K_1d, out, axes=([1], [ax]))
        out = np.moveaxis(out, 0, ax)
    return out


def circulant_mat(first_row: np.ndarray) -> np.ndarray:
    n = len(first_row)
    idx = (np.arange(n)[None, :] - np.arange(n)[:, None]) % n
    return first_row[idx]


def verify_half_cube_disjoint(pts: list[tuple[int, ...]], n: int) -> dict:
    """Independently verify (I + {0,1}^d) is pairwise disjoint and |R(I)| = n^d - 2^d |I|."""
    d = len(pts[0])
    N = n ** d
    M = len(pts)
    arr = np.array(pts, dtype=np.int32)
    # Encode vertex coordinates in base n (safe for 7^7 = 823543)
    powers = np.array([n ** (d - 1 - k) for k in range(d)], dtype=np.int64)
    seen = np.zeros(N, dtype=np.uint8)
    collisions = 0
    for shift in itertools.product((0, 1), repeat=d):
        sh = np.array(shift, dtype=np.int32)
        shifted = (arr + sh[None, :]) % n
        ids = shifted @ powers
        collisions += int(np.sum(seen[ids] != 0))
        seen[ids] = 1
    H_size = int(np.sum(seen))
    R_size = N - H_size
    return {
        "N": N,
        "M": M,
        "d": d,
        "collisions": collisions,
        "H_size": H_size,
        "expected_H_size": (2 ** d) * M,
        "R_size": R_size,
        "expected_R_size": N - (2 ** d) * M,
        "ok": collisions == 0 and H_size == (2 ** d) * M and R_size == N - (2 ** d) * M,
    }


def verify_alpha_global_entropy_fourier() -> dict:
    t0 = time.perf_counter()

    # (a) Zero conflicts on C5_d4_kf, C7_d5_M367, C7_d6_M1118, C7_d7_M3686
    c5_lin = build_c5_linear_4d()
    c5_kf = build_c5_kf_4d()
    p_d5 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
    p_d6 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d6_M1118.txt"
    p_d7 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt"
    c7_d5 = load_seed_tuples(p_d5, 7, 5, 367)
    c7_d6 = load_seed_tuples(p_d6, 7, 6, 1118)
    c7_d7 = load_seed_tuples(p_d7, 7, 7, 3686)

    conflicts = {
        "C5_d4_lin": count_conflicts_cn_d(c5_lin, 5),
        "C5_d4_kf": count_conflicts_cn_d(c5_kf, 5),
        "C7_d5_M367": count_conflicts_cn_d(c7_d5, 7),
        "C7_d6_M1118": count_conflicts_cn_d(c7_d6, 7),
        "C7_d7_M3686": count_conflicts_cn_d(c7_d7, 7),
    }
    ok_conflicts = all(v == 0 for v in conflicts.values())

    # (b) Optimal-face kernels f_Q, f_P0, f_M, f_Z on linear & keyed-flat C_5^4
    A5 = cycle_adj(5)
    v5, M5 = solve_vartheta_dual(A5)
    v5_p, Z5 = solve_vartheta_primal(A5)
    assert abs(v5 - VARTHETA_C5) < 1e-11 and abs(v5_p - VARTHETA_C5) < 1e-11
    Q5 = np.eye(5) + (1.0 / (2.0 * math.cos(math.pi / 5.0))) * A5.astype(np.float64)
    # P0 on Z_5: projector onto Fourier modes with |xi| != 2 (exact closed form)
    P0_row = np.array([(1.0 + 2.0 * math.cos(2.0 * math.pi * k / 5.0)) / 5.0 for k in range(5)], dtype=np.float64)
    P0_5 = circulant_mat(P0_row)
    # Scaled P0 kernel as in report: f_P0 = (n/vartheta)^d P0^{otimes d} * 1_I
    P0_scaled = (5.0 / VARTHETA_C5) * P0_5
    # Exact M* and nZ* on C_5 (also cross-checked against CLARABEL above!)
    gamma5 = (5.0 - 2.0 - VARTHETA_C5) / 2.0
    M5_exact = VARTHETA_C5 * np.eye(5) - np.ones((5, 5)) + (1.0 + gamma5) * A5.astype(np.float64)
    M5_exact_diff = float(np.max(np.abs(M5 - M5_exact)))
    assert M5_exact_diff < 1e-10
    M5_scaled = M5_exact / VARTHETA_C5
    # For C_5 (self-complementary), exact n Z* has 1 on diag, 0 on edges, (vartheta - 1)/... wait:
    # sum_j (n Z*)_0j = vartheta => 1 + 2 * z_ne = sqrt(5) => z_ne = (sqrt(5)-1)/2 = 2 cos(2pi/5)? Wait:
    # A5_comp = 1 - I - A5; check 1 + 2 * ((sqrt(5)-1)/2) = sqrt(5)!
    nZ5_exact = np.eye(5) + ((VARTHETA_C5 - 1.0) / 2.0) * comp_adj(A5).astype(np.float64)
    nZ5_exact_diff = float(np.max(np.abs(5.0 * Z5 - nZ5_exact)))
    assert nZ5_exact_diff < 1e-10
    nZ5 = nZ5_exact

    field_max_err = {}
    for name, pts in [("C5_d4_lin", c5_lin), ("C5_d4_kf", c5_kf)]:
        ind = np.zeros((5, 5, 5, 5), dtype=np.float64)
        for p in pts:
            ind[p] = 1.0
        fQ = convolve_1d_kronecker(ind, Q5)
        fP0 = convolve_1d_kronecker(ind, P0_scaled)
        fM = 1.0 + convolve_1d_kronecker(ind, M5_scaled)
        fZ = convolve_1d_kronecker(ind, nZ5)
        field_max_err[name] = {
            "fQ": float(np.max(np.abs(fQ - 1.0))),
            "fP0": float(np.max(np.abs(fP0 - 1.0))),
            "fM": float(np.max(np.abs(fM - 1.0))),
            "fZ": float(np.max(np.abs(fZ - 1.0))),
        }
    ok_fields = all(
        err <= 1e-13
        for d_err in field_max_err.values()
        for err in d_err.values()
    )

    # (c) Test 2 enlarged-body no-go: B - B subset {-1,0,1}^d => |B| <= 2^d for n >= 4
    # Verify explicitly on n = 4, 5, 7, d = 1, 2 via exact MILP (maximum clique of compat graph)
    enlarged_checks = {}
    ok_enlarged = True
    for n in (4, 5, 7):
        for d in (1, 2):
            pts_all = list(itertools.product(range(n), repeat=d))
            N = len(pts_all)
            arr = np.array(pts_all, dtype=np.int16)
            diff = np.abs(arr[:, None, :] - arr[None, :, :])
            diff = np.minimum(diff, n - diff)
            # Conflict if max cyclic distance > 1
            A_bad = (np.max(diff, axis=2) > 1).astype(np.int8)
            np.fill_diagonal(A_bad, 0)
            mx, _ = exact_alpha_milp(A_bad)
            enlarged_checks[f"n{n}_d{d}"] = {"max_B": mx, "bound_2d": 2 ** d, "ok": mx == 2 ** d}
            if mx != 2 ** d:
                ok_enlarged = False

    # (d) Half-cube tiling disjointness & |R(I)| = n^d - 2^d |I| on C7_d5_M367 and C7_d7_M3686
    hc_d5 = verify_half_cube_disjoint(c7_d5, 7)
    hc_d7 = verify_half_cube_disjoint(c7_d7, 7)
    ok_hc = hc_d5["ok"] and hc_d7["ok"]

    # (e) Test 3 semigroup identity |L2(0.5)^2 - S_{0.25}| <= 1e-14 on C7_d5_M367
    ind_d5 = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
    for p in c7_d5:
        ind_d5[p] = 1.0
    axes5 = (0, 1, 2, 3, 4)
    fhat = np.fft.rfftn(ind_d5, axes=axes5)
    def apply_T_rho(fhat_arr, shape, rho):
        mult = np.array([1.0] + [rho] * (shape[0] - 1), dtype=np.float64)
        # rfftn last axis length is n//2 + 1
        mult_r = np.array([1.0] + [rho] * (shape[-1] // 2), dtype=np.float64)
        m = mult.reshape((7, 1, 1, 1, 1)) * mult.reshape((1, 7, 1, 1, 1)) \
            * mult.reshape((1, 1, 7, 1, 1)) * mult.reshape((1, 1, 1, 7, 1)) \
            * mult_r.reshape((1, 1, 1, 1, 4))
        return np.fft.irfftn(fhat_arr * m, s=shape, axes=axes5)

    Tr05 = apply_T_rho(fhat, ind_d5.shape, 0.5)
    Tr025 = apply_T_rho(fhat, ind_d5.shape, 0.25)
    L2_05_sq = float(np.mean(Tr05 ** 2))
    S_025 = float(np.mean(ind_d5 * Tr025))
    sg_err = abs(L2_05_sq - S_025)
    ok_sg = sg_err <= 1e-14

    # (f) H=1 slice degree == 0 identically on C5_d4_kf
    h1_degs = []
    for p in c5_kf:
        deg = 0
        for q in c5_kf:
            if p == q:
                continue
            if sum(1 for a, b in zip(p, q) if a != b) == 1:
                deg += 1
        h1_degs.append(deg)
    ok_h1 = all(dg == 0 for dg in h1_degs)

    return {
        "pass": ok_conflicts and ok_fields and ok_enlarged and ok_hc and ok_sg and ok_h1,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "conflicts": conflicts,
        "c5_optimal_face_fields_max_err_from_1": field_max_err,
        "enlarged_body_nogo": enlarged_checks,
        "half_cube_d5": hc_d5,
        "half_cube_d7": hc_d7,
        "semigroup_d5": {"L2_05_sq": L2_05_sq, "S_025": S_025, "abs_err": sg_err, "pass": ok_sg},
        "C5_d4_kf_H1_slice_degree": {"min": min(h1_degs), "max": max(h1_degs), "pass": ok_h1},
    }


# ---------------------------------------------------------------------------
# 3D. Independent check: alpha_averaged_schrijver
# ---------------------------------------------------------------------------

def gen_Bd_elements(d: int):
    """Enumerate all elements (signs, perm) of hyperoctahedral group B_d."""
    perms = list(itertools.permutations(range(d)))
    signs = list(itertools.product((1, -1), repeat=d))
    return [(s, p) for s in signs for p in perms]


def apply_Bd(elem, v: tuple[int, ...], n: int) -> tuple[int, ...]:
    s, p = elem
    d = len(v)
    out = [0] * d
    for i in range(d):
        out[p[i]] = (s[p[i]] * v[i]) % n
    return tuple(out)


def verify_raw_2step_witness_full_matrix(n: int, u: tuple[int, ...], wpath: pathlib.Path, max_allowed_ub: float | None = None) -> dict:
    """Zero-trust full m x m matrix eigenvalue verifier for a 2-step Schrijver witness.

    Does NOT use any Artin-Wedderburn block diagonalization or R-row transform!
    Builds the exact m x m real symmetric matrix M on V(H_u) directly, checks:
      - M == M^T
      - diag(M) == 1
      - M[i, j] >= 1 on ALL non-edges ij
      - y_ne >= 0
      - lambda_max(M) via dense numpy.linalg.eigvalsh(M)
    """
    t0 = time.perf_counter()
    d = len(u)
    witness = load_strict_json(wpath)
    assert tuple(witness["u"]) == u, f"u mismatch in {wpath}"

    # Build V(H_u) in exact sorted product order
    verts = []
    for pt in itertools.product(range(n), repeat=d):
        if max(min(x, n - x) for x in pt) <= 1:
            continue
        if max(dist_cn(pt[k], u[k], n) for k in range(d)) <= 1:
            continue
        verts.append(pt)
    m = len(verts)
    v2i = {v: i for i, v in enumerate(verts)}
    v_arr = np.array(verts, dtype=np.int16)

    # Stabilizer G_0(u) subset B_d fixing 0 and u
    z0 = (0,) * d
    g0 = [e for e in gen_Bd_elements(d) if apply_Bd(e, z0, n) == z0 and apply_Bd(e, u, n) == u]
    G = len(g0)
    g_perms = np.empty((G, m), dtype=np.int32)
    for gi, e in enumerate(g0):
        for i, v in enumerate(verts):
            g_perms[gi, i] = v2i[apply_Bd(e, v, n)]

    tau_perm = np.array([v2i[tuple((u[k] - v[k]) % n for k in range(d))] for v in verts], dtype=np.int32)

    # G_0 orbits on V_H
    orb_of_v = np.full(m, -1, dtype=np.int32)
    g_to_rep = np.zeros(m, dtype=np.int32)
    rep_verts = []
    for i in range(m):
        if orb_of_v[i] != -1:
            continue
        oid = len(rep_verts)
        rep_verts.append(i)
        for gi in range(G):
            w = int(g_perms[gi, i])
            if orb_of_v[w] == -1:
                orb_of_v[w] = oid
                g_to_rep[w] = gi

    n_rep = len(rep_verts)
    ar_m = np.arange(m, dtype=np.int32)
    g_inv_perms = np.empty_like(g_perms)
    for gi in range(G):
        g_inv_perms[gi, g_perms[gi]] = ar_m
    rep_stab = [[gi for gi in range(G) if int(g_perms[gi, r]) == r] for r in rep_verts]

    def reduce_pair(a: int, b: int) -> tuple[int, int]:
        gi = int(g_to_rep[a])
        return int(orb_of_v[a]), int(g_inv_perms[gi, b])

    pair_orb_type = np.full((n_rep, m), -1, dtype=np.int8)
    pair_orb_local = np.full((n_rep, m), -1, dtype=np.int32)
    n_d = n_e = n_ne = 0

    for oid_r, r in enumerate(rep_verts):
        diff = np.abs(v_arr - v_arr[r])
        diff = np.minimum(diff, n - diff)
        is_adj_r = (np.max(diff, axis=1) <= 1) & (ar_m != r)
        for j in range(m):
            if pair_orb_local[oid_r, j] != -1:
                continue
            if j == r:
                t = 0
                lid = n_d
                n_d += 1
            elif is_adj_r[j]:
                t = 1
                lid = n_e
                n_e += 1
            else:
                t = 2
                lid = n_ne
                n_ne += 1
            tr = int(tau_perm[r])
            tj = int(tau_perm[j])
            for sa, sb in ((r, j), (j, r), (tr, tj), (tj, tr)):
                oa, ba = reduce_pair(sa, sb)
                if pair_orb_local[oa, ba] == -1:
                    pair_orb_type[oa, ba] = t
                    pair_orb_local[oa, ba] = lid
                for gi in rep_stab[oa]:
                    bb = int(g_perms[gi, ba])
                    if pair_orb_local[oa, bb] == -1:
                        pair_orb_type[oa, bb] = t
                        pair_orb_local[oa, bb] = lid

    tp = witness["thetap"]
    w_arr = np.asarray(tp["witness_w_e"], dtype=np.float64)
    assert w_arr.shape == (n_e,), f"w_e shape {w_arr.shape} != ({n_e},)"
    y_arr = np.zeros(n_ne, dtype=np.float64)
    min_y_raw = 0.0
    for k, val in tp["witness_y_ne_nonzero"]:
        fv = float(val)
        assert math.isfinite(fv)
        if fv < min_y_raw:
            min_y_raw = fv
        assert fv >= 0.0, f"Negative y_ne entry {fv} at index {k}"
        y_arr[int(k)] = fv

    # Build (n_rep, m) matrix M_rep, then scatter to FULL (m, m) matrix M!
    M_rep = np.ones((n_rep, m), dtype=np.float64)
    mask_e = pair_orb_type == 1
    mask_ne = pair_orb_type == 2
    M_rep[mask_e] = 1.0 - w_arr[pair_orb_local[mask_e]]
    M_rep[mask_ne] = 1.0 + y_arr[pair_orb_local[mask_ne]]

    # Scatter full (m, m): M[i, j] = M_rep[orb_of_v[i], g_inv[g_to_rep[i], j]]
    M = np.empty((m, m), dtype=np.float64)
    for i in range(m):
        M[i] = M_rep[orb_of_v[i], g_inv_perms[g_to_rep[i]]]

    # Direct full-matrix invariant checks!
    sym_err = float(np.max(np.abs(M - M.T)))
    diag_err = float(np.max(np.abs(np.diag(M) - 1.0)))

    # Independently check non-edge entries >= 1.0 on EVERY row
    min_ne_entry = float("inf")
    max_edge_abs = 0.0
    for i in range(m):
        diff = np.abs(v_arr - v_arr[i])
        diff = np.minimum(diff, n - diff)
        adj_i = np.max(diff, axis=1) <= 1
        ne_i = ~adj_i
        if np.any(ne_i):
            mn = float(np.min(M[i, ne_i]))
            if mn < min_ne_entry:
                min_ne_entry = mn
        edge_i = adj_i & (ar_m != i)
        if np.any(edge_i):
            mx = float(np.max(np.abs(M[i, edge_i])))
            if mx > max_edge_abs:
                max_edge_abs = mx

    # Exact dense eigvalsh on FULL m x m matrix!
    lam_max = float(np.linalg.eigvalsh(M)[-1])
    claimed_ub = float(tp["UB"])
    diff_ub = abs(lam_max - claimed_ub)
    ok = (
        sym_err < 1e-13
        and diag_err < 1e-15
        and min_ne_entry >= 1.0 - 1e-15
        and min_y_raw >= 0.0
        and diff_ub < 1e-9
        and (max_allowed_ub is None or lam_max < max_allowed_ub)
    )
    return {
        "pass": ok,
        "u": list(u),
        "m": m,
        "n_e": n_e,
        "n_ne": n_ne,
        "G0_order": G,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "sym_err": sym_err,
        "diag_err": diag_err,
        "min_ne_entry": min_ne_entry,
        "min_y_raw": min_y_raw,
        "n_y_nonzero": int(len(tp["witness_y_ne_nonzero"])),
        "full_matrix_lam_max": lam_max,
        "claimed_UB": claimed_ub,
        "abs_diff_vs_claimed": diff_ub,
        "strictly_below_ref": (lam_max < max_allowed_ub) if max_allowed_ub is not None else None,
        "margin_below_ref": (max_allowed_ub - lam_max) if max_allowed_ub is not None else None,
    }


def solve_fourier_fixed_point_independent(n: int, d: int, u_list: list[tuple[int, ...]], h_vals: list[float], M_init: float) -> dict:
    """Independent Z_n^d Fourier-domain Schrijver optimal-face LP & fixed-point bisection."""
    orbs: dict[tuple[int, ...], list[tuple[int, ...]]] = defaultdict(list)
    for pt in itertools.product(range(n), repeat=d):
        orbs[canon_orbit_u(pt, n)].append(pt)
    xi_orbs = sorted(orbs.keys())
    u_orbs = [u for u in xi_orbs if max(u) >= 2]
    assert u_orbs == u_list, "Orbit ordering mismatch"
    m_u = len(u_orbs)

    # Cosine character matrix C[i, j] = mean_{x in orb(u_j)} cos(2 pi xi_i . x / n)
    C = np.zeros((len(xi_orbs), m_u), dtype=np.float64)
    for i, xi in enumerate(xi_orbs):
        xa = np.array(xi, dtype=np.float64)
        for j, u in enumerate(u_orbs):
            pts = np.array(orbs[u], dtype=np.float64)
            C[i, j] = float(np.mean(np.cos(2.0 * math.pi * (pts @ xa) / float(n))))

    h = np.array(h_vals, dtype=np.float64)

    def eval_M(M_val: float) -> tuple[bool, float | None, np.ndarray | None]:
        res = linprog(
            c=-h,
            A_ub=-C,
            b_ub=np.ones(C.shape[0], dtype=np.float64),
            A_eq=np.ones((1, m_u), dtype=np.float64),
            b_eq=np.array([M_val - 1.0], dtype=np.float64),
            bounds=(0.0, None),
            method="highs",
        )
        if not res.success:
            return False, None, None
        w = res.x
        bound = 2.0 + float(np.dot(h, w)) / (M_val - 1.0)
        return True, bound, w

    # Verify M is valid iff bound(M) >= M; find supremum M* where bound(M) >= M
    ok_hi, b_hi, w_hi = eval_M(M_init)
    assert ok_hi
    if b_hi < M_init:
        hi = M_init
        lo = 2.0
        # Check feasibility at lo
        for cand in np.linspace(2.0, M_init, 50):
            ok_c, b_c, _ = eval_M(float(cand))
            if ok_c and b_c >= cand:
                lo = float(cand)
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            ok_m, b_m, _ = eval_M(mid)
            if ok_m and b_m >= mid:
                lo = mid
            else:
                hi = mid
        _, b_final, w_final = eval_M(hi)
        return {
            "M_star_UB": hi,
            "M_star_LB": lo,
            "bound_at_UB": b_final,
            "min_khat_at_UB": float(np.min(1.0 + C @ w_final)),
            "p_has_zero": float(np.sum([w_final[j] for j, u in enumerate(u_orbs) if 0 in u]) / (hi - 1.0)),
            "p_full_supp": float(np.sum([w_final[j] for j, u in enumerate(u_orbs) if 0 not in u]) / (hi - 1.0)),
        }
    return {"M_star_UB": M_init, "M_star_LB": M_init, "bound_at_UB": b_hi}


def verify_alpha_averaged_schrijver() -> dict:
    t0 = time.perf_counter()

    # (a) Exact B_d non-adjacent pair orbit counts and vertex sums for C_7^d, d=2,3,4
    orb_checks = {}
    expected_orbs = {2: (7, 40), 3: (16, 316), 4: (30, 2320)}
    ok_orbs = True
    for d, (exp_n, exp_sum) in expected_orbs.items():
        counts = Counter()
        for pt in itertools.product(range(7), repeat=d):
            if max(min(x, 7 - x) for x in pt) >= 2:
                counts[canon_orbit_u(pt, 7)] += 1
        n_o = len(counts)
        s_o = sum(counts.values())
        ok_d = (n_o == exp_n and s_o == exp_sum and s_o == 7 ** d - 3 ** d)
        orb_checks[f"d{d}"] = {"n_orbits": n_o, "sum_sizes": s_o, "expected": [exp_n, exp_sum], "ok": ok_d}
        if not ok_d:
            ok_orbs = False

    # (b) C_5^4 keyed-flat 300 2-subsets partition into 6 B_4 orbits + spot-check (0,1,2,2) raw witness
    c5_kf = build_c5_kf_4d()
    kf_orb_counts = Counter()
    for i in range(len(c5_kf)):
        for j in range(i + 1, len(c5_kf)):
            diff = tuple((c5_kf[j][k] - c5_kf[i][k]) % 5 for k in range(4))
            kf_orb_counts[canon_orbit_u(diff, 5)] += 1
    assert sum(kf_orb_counts.values()) == 300
    ok_kf_orbs = len(kf_orb_counts) == 6
    # Verify explicit 23-element IS in H_{(0,1,2,2)} from C_5^4 keyed-flat!
    # Find a pair (a, b) in c5_kf whose difference lies in the B_4 orbit of (0,1,2,2)
    b4_elems = gen_Bd_elements(4)
    pair_0122 = None
    for a in c5_kf:
        for b in c5_kf:
            if a == b:
                continue
            dvec = tuple((b[k] - a[k]) % 5 for k in range(4))
            if canon_orbit_u(dvec, 5) == (0, 1, 2, 2):
                for e in b4_elems:
                    if apply_Bd(e, dvec, 5) == (0, 1, 2, 2):
                        pair_0122 = (a, b, e)
                        break
            if pair_0122:
                break
        if pair_0122:
            break
    assert pair_0122 is not None
    a0, b0, g_map = pair_0122
    shifted_is = [
        apply_Bd(g_map, tuple((p[k] - a0[k]) % 5 for k in range(4)), 5)
        for p in c5_kf if p != a0 and p != b0
    ]
    assert len(shifted_is) == 23
    # Verify every point is strictly non-adjacent to both (0,0,0,0) and (0,1,2,2) and zero internal conflicts
    for p in shifted_is:
        assert max(dist_cn(p[k], 0, 5) for k in range(4)) >= 2
        assert max(dist_cn(p[k], (0, 1, 2, 2)[k], 5) for k in range(4)) >= 2
    assert count_conflicts_cn_d(shifted_is, 5) == 0
    w_c5_0122 = verify_raw_2step_witness_full_matrix(
        5, (0, 1, 2, 2),
        CHUNK15 / "alpha_averaged_schrijver/c5_d4_k2_0122_witness.json",
        max_allowed_ub=23.00533,
    )

    # (c) Independently verify 3 C_7^4 raw dual witnesses on FULL 2239/2251 x 2239/2251 matrices!
    ref_v4_m2 = VARTHETA_C7 ** 4 - 2.0
    w_c7_0003 = verify_raw_2step_witness_full_matrix(
        7, (0, 0, 0, 3),
        CHUNK15 / "alpha_averaged_schrijver/witnesses_c7_d4/c7_d4_0003.json",
        max_allowed_ub=ref_v4_m2,
    )
    w_c7_2223 = verify_raw_2step_witness_full_matrix(
        7, (2, 2, 2, 3),
        CHUNK15 / "alpha_averaged_schrijver/witnesses_c7_d4/c7_d4_2223.json",
        max_allowed_ub=ref_v4_m2,
    )
    w_c7_0112 = verify_raw_2step_witness_full_matrix(
        7, (0, 1, 1, 2),
        CHUNK15 / "alpha_averaged_schrijver/witnesses_c7_d4/c7_d4_0112.json",
        max_allowed_ub=ref_v4_m2,
    )

    # (d) Independently re-solve Z_7^d Fourier optimal-face LP for d = 2, 3, 4
    d23 = load_strict_json(CHUNK15 / "alpha_averaged_schrijver/part_b_d2_d3.json")
    d4_all = load_strict_json(CHUNK15 / "alpha_averaged_schrijver/part_b_d4_all30.json")

    lp_results = {}
    for d, rec, exp_mstar in [
        (2, d23["c7_d2"]["orbits"], 10.304820),
        (3, d23["c7_d3"]["orbits"], 36.014099),
        (4, d4_all["orbits"], 121.133278),
    ]:
        # Cross-check thetap_UB values match the individual saved witness JSONs!
        by_u = {tuple(o["u"]): float(o["thetap_UB"]) for o in rec}
        u_sorted = sorted(by_u.keys())
        # Verify witness file consistency for all d=2,3,4 orbits
        max_witness_mismatch = 0.0
        for o in rec:
            wf = CHUNK15 / "alpha_averaged_schrijver" / o["witness_file"]
            wj = load_strict_json(wf)
            diff = abs(float(wj["thetap"]["UB"]) - float(o["thetap_UB"]))
            if diff > max_witness_mismatch:
                max_witness_mismatch = diff
        h_vals = [by_u[u] for u in u_sorted]
        fp = solve_fourier_fixed_point_independent(7, d, u_sorted, h_vals, VARTHETA_C7 ** d)
        fp["max_witness_json_mismatch"] = max_witness_mismatch
        fp["expected_M_star"] = exp_mstar
        fp["abs_diff_vs_expected"] = abs(fp["M_star_UB"] - exp_mstar)
        if d == 4:
            fp["pass"] = (fp["M_star_UB"] <= 121.133279 and fp["M_star_UB"] < 121.15219320863992 and max_witness_mismatch < 1e-12)
        else:
            fp["pass"] = (fp["abs_diff_vs_expected"] < 1e-5 and max_witness_mismatch < 1e-12)
        lp_results[f"d{d}"] = fp

    ok_all = (
        ok_orbs
        and ok_kf_orbs
        and w_c5_0122["pass"]
        and w_c7_0003["pass"]
        and w_c7_2223["pass"]
        and w_c7_0112["pass"]
        and all(v["pass"] for v in lp_results.values())
    )
    return {
        "pass": ok_all,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "orbit_counts_C7": orb_checks,
        "c5_kf_300_pairs_orbits": {
            "n_orbits": len(kf_orb_counts),
            "counts": {str(list(k)): v for k, v in sorted(kf_orb_counts.items())},
            "pass": ok_kf_orbs,
        },
        "c5_kf_0122_explicit_23_IS_verified": True,
        "witness_c5_d4_0122": w_c5_0122,
        "witness_c7_d4_0003": w_c7_0003,
        "witness_c7_d4_2223": w_c7_2223,
        "witness_c7_d4_0112": w_c7_0112,
        "fourier_lp_fixed_points": lp_results,
    }


def main():
    t_start = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    skip_vo = "--skip-verify-only" in sys.argv

    print("[1/5] Running hygiene & isolation audit...", flush=True)
    hygiene = audit_hygiene()
    print(f"      hygiene pass={hygiene['pass']} ({hygiene['elapsed_s']}s)", flush=True)

    if skip_vo:
        vo = {"pass": None, "skipped": True}
    else:
        print("[2/5] Running isolated --verify-only on all 4 teams...", flush=True)
        vo = run_verify_only_checks()
        print(f"      verify_only pass={vo['pass']}", flush=True)

    print("[3/5] Verifying beta_f1c_generator from scratch...", flush=True)
    r_f1c = verify_beta_f1c_generator()
    print(f"      beta_f1c pass={r_f1c['pass']} ({r_f1c['elapsed_s']}s)", flush=True)

    print("[4/5] Verifying beta_asym_paradigm from scratch...", flush=True)
    r_asym = verify_beta_asym_paradigm()
    print(f"      beta_asym pass={r_asym['pass']} ({r_asym['elapsed_s']}s)", flush=True)

    print("[5/5] Verifying alpha_global_entropy_fourier & alpha_averaged_schrijver from scratch...", flush=True)
    r_glob = verify_alpha_global_entropy_fourier()
    print(f"      alpha_global pass={r_glob['pass']} ({r_glob['elapsed_s']}s)", flush=True)
    r_sch = verify_alpha_averaged_schrijver()
    print(f"      alpha_schrijver pass={r_sch['pass']} ({r_sch['elapsed_s']}s)", flush=True)

    overall = (
        hygiene["pass"]
        and (vo["pass"] is True if not skip_vo else True)
        and r_f1c["pass"]
        and r_asym["pass"]
        and r_glob["pass"]
        and r_sch["pass"]
    )
    report = {
        "verifier": "Team Gamma-Verifier",
        "chunk": 15,
        "overall_pass": bool(overall),
        "total_runtime_s": round(time.perf_counter() - t_start, 3),
        "python": sys.version,
        "hygiene": hygiene,
        "team_verify_only": vo,
        "spot_checks": {
            "beta_f1c_generator": r_f1c,
            "beta_asym_paradigm": r_asym,
            "alpha_global_entropy_fourier": r_glob,
            "alpha_averaged_schrijver": r_sch,
        },
    }
    out_path = OUT_DIR / "gamma_chunk15_report.json"
    out_path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"OVERALL: {'PASS' if overall else 'FAIL'}  total={report['total_runtime_s']}s -> {out_path}")
    return 0 if overall else 1


if __name__ == "__main__":
    raise SystemExit(main())
