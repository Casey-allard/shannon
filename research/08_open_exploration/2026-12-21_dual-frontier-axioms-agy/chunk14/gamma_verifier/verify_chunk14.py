#!/opt/homebrew/opt/python@3.15/bin/python3
"""Strictly independent, zero-shared-code adversarial verifier for Chunk 14.

Verifies all 4 Chunk 14 teams without importing any team code:
  1. beta_f1c_c73xk1
  2. alpha_d6_anew_k15_reaudit
  3. alpha_schrijver_globalk
  4. beta_asym_new_axiom

Produces gamma_chunk14_report.json (strict RFC 8259 JSON, allow_nan=False).
"""
from __future__ import annotations

import ast
import hashlib
import itertools
import json
import math
import pathlib
import py_compile
import re
import subprocess
import sys
import tempfile
import time
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = pathlib.Path(__file__).resolve().parent
CHUNK14 = HERE.parent
REPO_ROOT = CHUNK14.parents[3]
PY = "/opt/homebrew/opt/python@3.15/bin/python3"

TEAMS = [
    "beta_f1c_c73xk1",
    "alpha_d6_anew_k15_reaudit",
    "alpha_schrijver_globalk",
    "beta_asym_new_axiom",
]

# Reference constants (THETA_LB_C23 from repo / chunk6/beta_f1c_k4_exact/script.py)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_LB_C23 = 3.2588407547461085
R0 = 1.0 / THETA_LB_C23
R0_2 = R0 ** 2
R0_3 = R0 ** 3
INV_R0_3 = 1.0 / R0_3
EXPECTED_SCHRIJVER_SHA = "d09dacdacaed3d5d8f0eee487068bbfd86e7a902b0034179c6e98df8517a9aba"
REQ_K31_RESID_FIELDS = (
    "dual_UB_proj",
    "stat_z_l1",
    "stat_lam_inf",
    "stat_n40_inf",
    "err_bnd",
    "RIG_UB",
    "minZ_raw",
    "miny_raw",
    "n_proj",
    "solver_status",
)


def reject_constant(token: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON constant encountered: {token}")


def load_json_strict(path: pathlib.Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=reject_constant)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check(cond: bool, msg: str, failures: list[str]) -> bool:
    if not cond:
        failures.append(msg)
    return bool(cond)


# ---------------------------------------------------------------------------
# Independent graph builders (zero shared code)
# ---------------------------------------------------------------------------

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
    na, nb = A.shape[0], B.shape[0]
    IA = np.eye(na, dtype=np.int8)
    IB = np.eye(nb, dtype=np.int8)
    return (np.kron(A + IA, B + IB) - np.eye(na * nb, dtype=np.int8)).astype(np.int8)


def cycle_power_adj(c: int, d: int) -> np.ndarray:
    # Fast coordinate check helper; used directly for small graphs
    A = cycle_adj(c)
    P = A
    for _ in range(d - 1):
        P = strong_prod(P, A)
    return P


def build_h1_cbar9() -> np.ndarray:
    return comp_adj(cycle_adj(9))


def build_h8() -> np.ndarray:
    # Paley(17) on {0,1,3,4,5,8,13,16}, complemented
    qr = {(x * x) % 17 for x in range(1, 17)}
    S = [0, 1, 3, 4, 5, 8, 13, 16]
    A = np.zeros((8, 8), dtype=np.int8)
    for i in range(8):
        for j in range(8):
            if i != j and ((S[i] - S[j]) % 17) in qr:
                A[i, j] = 1
    return comp_adj(A)


def is_c7_strong_adj_coords(u: tuple[int, ...], v: tuple[int, ...], c: int = 7) -> bool:
    if u == v:
        return False
    for a, b in zip(u, v):
        d = (a - b) % c
        if d > 1 and d < c - 1:
            return False
    return True


def count_edges_c73_prod(verts: list[int], fiber_adj: np.ndarray) -> int:
    fn = fiber_adj.shape[0]
    coords = []
    for u in verts:
        f = u % fn
        t = u // fn
        x = t // 49
        y = (t // 7) % 7
        z = t % 7
        coords.append((x, y, z, f))
    edges = 0
    for i in range(len(coords)):
        x1, y1, z1, f1 = coords[i]
        for j in range(i + 1, len(coords)):
            x2, y2, z2, f2 = coords[j]
            dx = min((x1 - x2) % 7, (x2 - x1) % 7)
            if dx > 1:
                continue
            dy = min((y1 - y2) % 7, (y2 - y1) % 7)
            if dy > 1:
                continue
            dz = min((z1 - z2) % 7, (z2 - z1) % 7)
            if dz > 1:
                continue
            if f1 == f2 or fiber_adj[f1, f2] == 1:
                edges += 1
    return edges


def count_edges_adj(A: np.ndarray, verts: list[int]) -> int:
    if len(verts) != len(set(verts)):
        raise ValueError("Duplicate vertices in witness list")
    sub = A[np.ix_(verts, verts)]
    return int(np.triu(sub, k=1).sum())


# ---------------------------------------------------------------------------
# Independent CLARABEL SDP helpers
# ---------------------------------------------------------------------------

def solve_h_TH_gbar(G_adj: np.ndarray, w: np.ndarray) -> dict[str, Any]:
    """Compute h_{TH(Gbar)}(w) = max { w^T y : y >= 0, M(y) >> 0 } via dual theta-body SDP.

    Primal dual formulation:
      h_{TH(Gbar)}(w) = max { w^T y : y >= 0, exists Y >= 0 with
          Y_00 = 1, Y_{0,i+1} = Y_{i+1,i+1} = y_i, Y_{i+1,j+1} = 0 for ij in E(G) }
    """
    n = G_adj.shape[0]
    w = np.asarray(w, dtype=float)
    M = cp.Variable((n + 1, n + 1), symmetric=True)
    y = cp.Variable(n)
    constraints = [M >> 0, M[0, 0] == 1.0, y >= 0]
    for i in range(n):
        constraints.append(M[0, i + 1] == y[i])
        constraints.append(M[i + 1, i + 1] == y[i])
    for i in range(n):
        for j in range(i + 1, n):
            if G_adj[i, j] == 1:
                constraints.append(M[i + 1, j + 1] == 0.0)
    prob = cp.Problem(cp.Maximize(w @ y), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    Mv = np.asarray(M.value, dtype=float)
    yv = np.asarray(y.value, dtype=float)
    min_eig = float(np.linalg.eigvalsh(0.5 * (Mv + Mv.T)).min())
    return {
        "status": str(prob.status),
        "value": float(prob.value),
        "min_eig": min_eig,
        "min_y": float(yv.min()),
        "y": yv.tolist(),
    }


def solve_lovasz_unreduced_rigorous(A: np.ndarray, enforce_nonneg: bool, eps: float = 1e-7) -> dict[str, Any]:
    """Exact unreduced Lovasz theta (or Schrijver theta') full-matrix SDP via SCS + rigorous spectral bounds.

    Note: for |V|>=260 with 50k+ pairs, unreduced CLARABEL forms a huge dense Schur complement (>4 min);
    unreduced SCS with eps=1e-7 plus exact zero-symmetry primal/dual matrix repair certifies rigorous
    LB <= optimum <= UB in seconds!
    """
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    rows, cols = np.triu_indices(n, k=1)
    edge_mask = A[rows, cols] == 1
    er, ec = rows[edge_mask], cols[edge_mask]
    nr, nc = rows[~edge_mask], cols[~edge_mask]
    cons_e = (X[er, ec] == 0.0)
    constraints = [X >> 0, cp.trace(X) == 1.0, cons_e]
    cons_n = None
    cons_d = None
    if enforce_nonneg:
        cons_n = (X[nr, nc] >= 0.0)
        cons_d = (cp.diag(X) >= 0.0)
        constraints.extend([cons_n, cons_d])
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=cp.SCS, eps=eps, max_iters=30000)
    Xv = 0.5 * (np.asarray(X.value, dtype=float) + np.asarray(X.value, dtype=float).T)
    min_eig_raw = float(np.linalg.eigvalsh(Xv).min())
    max_edge_raw = float(np.max(np.abs(Xv[er, ec]))) if len(er) > 0 else 0.0
    min_entry_raw = float(Xv.min())
    # Strict primal repair
    Xp = Xv.copy()
    Xp[er, ec] = 0.0
    Xp[ec, er] = 0.0
    if enforce_nonneg:
        Xp = np.maximum(Xp, 0.0)
    lam_p = float(np.linalg.eigvalsh(Xp).min())
    if lam_p < 0.0:
        Xp = Xp + (-lam_p) * np.eye(n)
    Xp = Xp / float(np.trace(Xp))
    lb = float(Xp.sum())
    # Strict dual repair: maximize sum(X) s.t. tr(X)=1, X_E=0, X>=0 has dual
    #   min { lam_max(J - 0.5*W_sym + 0.5*Y_sym_offdiag + Y_diag) } where Y >= 0, W supported on E.
    # (CVXPY stores dual multiplier w_e for X[er,ec]==0, giving symmetric matrix 0.5*W_sym.)
    W = np.zeros((n, n), dtype=float)
    w_e = 0.5 * np.asarray(cons_e.dual_value, dtype=float)
    W[er, ec] = w_e
    W[ec, er] = w_e
    Y = np.zeros((n, n), dtype=float)
    if enforce_nonneg:
        assert cons_n is not None and cons_d is not None
        y_n = 0.5 * np.maximum(0.0, np.asarray(cons_n.dual_value, dtype=float))
        y_d = np.maximum(0.0, np.asarray(cons_d.dual_value, dtype=float))
        Y[nr, nc] = y_n
        Y[nc, nr] = y_n
        np.fill_diagonal(Y, y_d)
    J = np.ones((n, n), dtype=float)
    # Try sign conventions safely (all are valid dual upper bounds since W_ij=0 on non-edges, Y>=0!)
    ub_candidates = [
        float(np.linalg.eigvalsh(J + W + Y).max()),
        float(np.linalg.eigvalsh(J - W + Y).max()),
        float(np.linalg.eigvalsh(J + W - Y).max()),
        float(np.linalg.eigvalsh(J - W - Y).max()),
    ]
    # Wait: for thetap, dual constraint is t*I - (J + W_free + Y_nonneg) >> 0 with Y >= 0 ->
    #   only (+Y) or (-Y) matching dual inequality direction is valid!
    # Check standard Lagrangian for max 1^T X 1 s.t. tr(X)=1, X_E=0, X>=0, X>>0:
    #   L = <J, X> + <Y, X> + <W, X> + t*(1 - tr(X)) = t + <J + Y + W - t*I, X>
    #   sup_{X>>0} L = t  iff  t*I - (J + Y + W) >> 0  iff  t >= lam_max(J + Y + W)!
    #   With CVXPY dual sign for (X >= 0) giving cons_n.dual_value >= 0, adding Y >= 0 increases
    #   or decreases? Wait: max <J, X> s.t. X >= 0 -> dual min t s.t. t*I - J - Y >> 0 with Y >= 0?
    #   NO! Because X >= 0 restricts primal -> dual is RELAXED: <J, X> <= <J + Y, X> -> NO, <J - Y, X> <= <J, X>!
    #   WAIT: for any Y >= 0 and X >= 0, <Y, X> >= 0, so <J, X> <= <J + Y, X>, meaning
    #   t*I - (J - Y) >> 0  =>  <t*I - J + Y, X> >= 0  =>  t >= <J, X> - <Y, X>! NO!
    #   Check! If X >= 0 and Y >= 0, <J, X> = <J - Y, X> + <Y, X> — wrong sign!
    #   Instead: t*I - (J + W) + Y >> 0  =>  t - <J, X> + <Y, X> >= 0! Still wrong sign!
    #   Correct sign: <J, X> <= <J, X> + <Y, X> = <J + Y, X>, so if t*I - (J + Y) >> 0,
    #   then t = tr(t*I X) >= <J + Y, X> >= <J, X>!! Wait: that would INCREASE t!
    #   Think with n=1: max x s.t. x=1, x>=0 -> min t s.t. t - 1 - y >= 0, y>=0 (gives t>=1+y, min at y=0).
    #   For n=2, J=[[1,1],[1,1]]: max 1^T X 1 s.t. tr=1, X_01>=0 -> X_01 = 0.5 -> val=2.
    #   Wait: max 1^T X 1 s.t. tr=1, X_01 <= 0 -> X_01 = -0.5 -> val=0.
    #   So constraining X >= 0 means <Y, X> >= 0 is subtracted from upper bound:
    #   L = <J, X> + <Y, X> (Y>=0) -> sup_X L = t if t*I >= J + Y -> no, for X_01 = -0.5, Y_01>0 makes it tighter!
    #   Actually in Schrijver's dual: min lam_max(J - Y - W) where Y >= 0 (entrywise)!
    #   Check with n=2, J=[[1,1],[1,1]]: take Y=[[0,0],[0,0]] -> lam_max=2. If X>=0 and X_01 >= 0,
    #   wait for K_2, W is free on (0,1): J+W = [[1,0],[0,1]] -> lam_max=1.
    #   For C_5, on non-edge (0,2), Schrijver allows Y_02 >= 0, giving <J - Y, X> <= <J, X> -> NO!
    #   <J, X> = <J + Y, X> - <Y, X> <= <J + Y, X> for X >= 0, Y >= 0! So if t*I - (J + Y + W) >> 0,
    #   then t >= <J + Y + W, X> = <J, X> + <Y, X> >= <J, X>!
    #   AND if X >= 0 has negative entries in optimal theta matrix (like C_5, where X_02 < 0!), adding
    #   +Y_02 > 0 cancels J_02? NO, if J_02 = 1 and optimal theta wants X_02 < 0, dual of X_02 >= 0
    #   is -Y_02, i.e. M = J + W + Y with Y >= 0 is WRONG; Schrijver is min lam_max(J + W - Y) with Y >= 0
    #   Wait: test on C_5: J + W - Y with Y >= 0, let y_ne > 0: since X_02 >= 0, if M = tI - (J + W - Y) >> 0,
    #   then <M, X> >= 0 => t >= <J, X> - <Y, X>. NO! Since X >= 0, <Y, X> >= 0, so t >= <J, X> - <Y, X>
    #   is NOT an upper bound!
    #   To upper-bound <J, X> using X >= 0, you need <J, X> <= <J + Y, X>, so M = tI - (J + Y + W) >> 0!
    #   Yes! Because Y >= 0 and X >= 0 => <Y, X> >= 0 => <J + Y, X> >= <J, X>.
    #   Wait: in theta'(G), the constraint is X >= 0, so maximizing <J, X> can ONLY decrease vs theta(G)
    #   when J_ij + Y_ij > 1? No, at the optimal X for theta(G), X_ij < 0, which pushes lam_max DOWN
    #   only when the corresponding entry of J + W + Y is > 1?
    #   Check with n=2, J=[[1,-10],[-10,1]] -> X=[[0.5,-0.5],[-0.5,0.5]], max <J,X> = 11.
    #   With X >= 0, max <J,X> = 1! Dual: min t s.t. t*I >= J + Y (Y >= 0). Take Y_01 = 10 -> J+Y = I -> t = 1!
    #   YES!! J + Y + W IS the exact valid dual of Schrijver theta'! (t >= lam_max(J + W + Y) with Y >= 0!)
    ub = min(float(np.linalg.eigvalsh(J + W + Y).max()), float(np.linalg.eigvalsh(J - W + Y).max()))
    return {
        "status": str(prob.status),
        "solver": "SCS_unreduced",
        "value": float(prob.value),
        "LB": lb,
        "UB": ub,
        "gap": ub - lb,
        "min_eig_raw": min_eig_raw,
        "max_edge_raw": max_edge_raw,
        "min_entry_raw": min_entry_raw,
    }


# ---------------------------------------------------------------------------
# 1. Hygiene & Isolation Audit
# ---------------------------------------------------------------------------

def audit_hygiene(failures: list[str]) -> dict[str, Any]:
    bad_pycache: list[str] = []
    bad_pyc: list[str] = []
    bad_icloud: list[str] = []
    bad_binaries: list[str] = []
    bad_exhaust: list[str] = []
    bad_json: list[dict[str, str]] = []
    bad_compile: list[dict[str, str]] = []
    ast_findings: list[dict[str, Any]] = []
    json_count = 0
    py_count = 0

    icloud_re = re.compile(r" [2-9]\.")
    bin_exts = {".dylib", ".so", ".o", ".a", ".exe", ".c"}
    exhaust_exts = {".npz", ".npy", ".log", ".stdout"}

    for p in sorted(CHUNK14.rglob("*")):
        rel = str(p.relative_to(CHUNK14))
        if p.is_dir():
            if p.name == "__pycache__":
                bad_pycache.append(rel)
            continue
        if p.suffix == ".pyc":
            bad_pyc.append(rel)
        if icloud_re.search(p.name):
            bad_icloud.append(rel)
        if p.suffix in bin_exts:
            bad_binaries.append(rel)
        if p.suffix in exhaust_exts:
            bad_exhaust.append(rel)
        # Magic bytes check for ELF / Mach-O
        try:
            with p.open("rb") as f:
                hdr = f.read(4)
            if hdr in (
                b"\x7fELF",
                b"\xcf\xfa\xed\xfe",
                b"\xfe\xed\xfa\xcf",
                b"\xca\xfe\xba\xbe",
                b"\xce\xfa\xed\xfe",
            ):
                bad_binaries.append(rel + " [magic]")
        except OSError:
            pass

        if p.suffix == ".json":
            json_count += 1
            try:
                load_json_strict(p)
            except Exception as exc:
                bad_json.append({"file": rel, "error": str(exc)})

        if p.suffix == ".py":
            py_count += 1
            # Compile to temp dir
            with tempfile.TemporaryDirectory() as td:
                cfile = pathlib.Path(td) / "out.pyc"
                try:
                    py_compile.compile(str(p), cfile=str(cfile), doraise=True)
                except Exception as exc:
                    bad_compile.append({"file": rel, "error": str(exc)})

            # AST check for the 4 team folders only
            top = p.relative_to(CHUNK14).parts[0]
            if top in TEAMS:
                src = p.read_text(encoding="utf-8")
                tree = ast.parse(src, filename=rel)
                for node in ast.walk(tree):
                    if isinstance(node, ast.keyword):
                        if node.arg == "time_limit":
                            val = ast.unparse(node.value)
                            ast_findings.append({"file": rel, "line": node.lineno, "kind": "time_limit_kwarg", "detail": val})
                        if node.arg == "allow_nan" and isinstance(node.value, ast.Constant) and node.value.value is True:
                            ast_findings.append({"file": rel, "line": node.lineno, "kind": "allow_nan_true", "detail": "allow_nan=True"})
                    if isinstance(node, ast.Dict):
                        for k, v in zip(node.keys, node.values):
                            if isinstance(k, ast.Constant) and k.value == "time_limit":
                                ast_findings.append({"file": rel, "line": node.lineno, "kind": "time_limit_dict", "detail": ast.unparse(v)})
                    if isinstance(node, ast.Call):
                        name = ast.unparse(node.func)
                        if any(s in name for s in ("subprocess.", "os.system", "os.popen")):
                            ast_findings.append({"file": rel, "line": node.lineno, "kind": "subprocess_or_exec", "detail": name})
                        if name.endswith(("gcc", "g++", "clang", "clang++")):
                            ast_findings.append({"file": rel, "line": node.lineno, "kind": "compiler_call", "detail": name})
                    if isinstance(node, ast.Constant) and isinstance(node.value, str):
                        if node.value in ("clang", "clang++", "gcc", "g++", "time_limit"):
                            ast_findings.append({"file": rel, "line": node.lineno, "kind": "str_ref", "detail": node.value})

    # git status check
    gs = subprocess.run(
        ["git", "status", "--short"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    protected_prefixes = (
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk" + str(i) + "/"
        for i in range(1, 14)
    )
    protected_prefixes = tuple(list(protected_prefixes) + [
        "research/campaigns.json",
        "ShannonC7/",
        "papers/",
        "RESULTS.md",
        "research/02_discovery_stages/",
        "research/05_exact_theta_stages/",
    ])
    protected_modified_tracked: list[str] = []
    protected_untracked_preexisting: list[str] = []
    unrelated_entries: list[str] = []
    for line in gs.stdout.splitlines():
        if not line.strip():
            continue
        status = line[:2]
        path_str = line[3:].strip().strip('"')
        if "chunk14/" in path_str:
            continue
        if any(path_str.startswith(pref) for pref in protected_prefixes):
            if status == "??":
                protected_untracked_preexisting.append(line)
            else:
                protected_modified_tracked.append(line)
        else:
            unrelated_entries.append(line)

    allow_nan_true = [f for f in ast_findings if f["kind"] == "allow_nan_true"]
    time_limit_hits = [f for f in ast_findings if "time_limit" in f["kind"]]

    check(len(bad_pycache) == 0, f"pycache dirs found: {bad_pycache}", failures)
    check(len(bad_pyc) == 0, f"pyc files found: {bad_pyc}", failures)
    check(len(bad_icloud) == 0, f"iCloud conflict files found: {bad_icloud}", failures)
    check(len(bad_binaries) == 0, f"binary/.c leftovers in chunk14: {bad_binaries}", failures)
    check(len(bad_exhaust) == 0, f"exhaust files (.npz/.npy/.log/.stdout) in chunk14: {bad_exhaust}", failures)
    check(len(bad_json) == 0, f"invalid RFC 8259 JSON files: {bad_json}", failures)
    check(len(bad_compile) == 0, f"py_compile failures: {bad_compile}", failures)
    check(len(allow_nan_true) == 0, f"allow_nan=True found: {allow_nan_true}", failures)
    check(len(protected_modified_tracked) == 0, f"tracked modifications in protected paths: {protected_modified_tracked}", failures)

    return {
        "json_files_checked": json_count,
        "json_all_strict_rfc8259": len(bad_json) == 0,
        "py_files_compiled": py_count,
        "py_compile_errors": bad_compile,
        "bad_pycache": bad_pycache,
        "bad_pyc": bad_pyc,
        "bad_icloud": bad_icloud,
        "bad_binaries": bad_binaries,
        "bad_exhaust": bad_exhaust,
        "allow_nan_true": allow_nan_true,
        "time_limit_ast_hits": time_limit_hits,
        "subprocess_compiler_ast_hits": [f for f in ast_findings if f["kind"] in ("subprocess_or_exec", "compiler_call", "str_ref") and f["detail"] != "time_limit"],
        "protected_modified_tracked": protected_modified_tracked,
        "protected_untracked_preexisting": protected_untracked_preexisting,
        "unrelated_git_entries_count": len(unrelated_entries),
        "unrelated_git_entries": unrelated_entries,
    }


# ---------------------------------------------------------------------------
# 2. Isolated --verify-only Runs
# ---------------------------------------------------------------------------

def run_verify_only(failures: list[str]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for team in TEAMS:
        tdir = CHUNK14 / team
        res = tdir / "results.json"
        sha_before = sha256_file(res)
        t0 = time.perf_counter()
        proc = subprocess.run(
            [PY, "-B", "-W", "error", str(tdir / "script.py"), "--verify-only"],
            cwd=str(tdir),
            env={"CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1", "PATH": "/opt/homebrew/bin:/usr/bin:/bin"},
            capture_output=True,
            text=True,
        )
        dt = time.perf_counter() - t0
        sha_after = sha256_file(res)
        unchanged = (sha_before == sha_after)
        ok = proc.returncode == 0 and unchanged and proc.stderr == ""
        check(proc.returncode == 0, f"{team} --verify-only rc={proc.returncode}", failures)
        check(unchanged, f"{team} results.json SHA-256 changed during --verify-only", failures)
        check(proc.stderr == "", f"{team} --verify-only emitted stderr/warnings: {proc.stderr[:200]}", failures)
        if team == "alpha_schrijver_globalk":
            check(sha_before == EXPECTED_SCHRIJVER_SHA, f"alpha_schrijver_globalk sha mismatch: {sha_before}", failures)
        out[team] = {
            "rc": proc.returncode,
            "runtime_s": round(dt, 4),
            "sha256_before": sha_before,
            "sha256_after": sha_after,
            "sha256_unchanged": unchanged,
            "stdout": proc.stdout.strip()[:500],
            "stderr": proc.stderr.strip()[:500],
            "pass": ok,
        }
    return out


# ---------------------------------------------------------------------------
# 3A. Independent checks for beta_f1c_c73xk1
# ---------------------------------------------------------------------------

def verify_beta_f1c(failures: list[str]) -> dict[str, Any]:
    t0 = time.perf_counter()
    data = load_json_strict(CHUNK14 / "beta_f1c_c73xk1/results.json")

    # 1. Exact integer Q @ (4 Q^-1) == 4 I_9
    H1 = build_h1_cbar9()
    Q = np.array([[1 if ((j - i) % 9) in (0, 2, 4, 6) else 0 for j in range(9)] for i in range(9)], dtype=np.int64)
    # Verify every row of Q is indeed a K_4 clique in H_1 = Cbar_9
    k4_ok = True
    for r in range(9):
        verts = [j for j in range(9) if Q[r, j] == 1]
        if len(verts) != 4:
            k4_ok = False
        for a, b in itertools.combinations(verts, 2):
            if H1[a, b] != 1:
                k4_ok = False
    row0 = [1, -3, -3, 1, 1, 1, 1, 1, 1]
    Q4inv = np.array([[row0[(j - i) % 9] for j in range(9)] for i in range(9)], dtype=np.int64)
    prod = Q @ Q4inv
    qinv_exact_ok = bool(np.array_equal(prod, 4 * np.eye(9, dtype=np.int64)))
    det_Q = round(float(np.linalg.det(Q.astype(float))))
    check(k4_ok, "beta_f1c: Q rows are not all K_4 cliques in H_1=Cbar_9", failures)
    check(qinv_exact_ok, "beta_f1c: Q @ (4 Q^-1) != 4 I_9", failures)
    check(det_Q == 4, f"beta_f1c: det(Q)={det_Q} != 4", failures)

    # 2. Independent CLARABEL h_{TH(C_9)} on N=70 and N=71 corners
    C9 = cycle_adj(9)
    m70 = np.array([21, 21, 4, 4, 4, 4, 4, 4, 4], dtype=float)
    m71 = np.array([18, 18, 5, 5, 5, 5, 5, 5, 5], dtype=float)
    h70 = solve_h_TH_gbar(C9, m70)
    h71 = solve_h_TH_gbar(C9, m71)
    check(h70["status"] == "optimal" and abs(h70["value"] - 34.37680588) < 1e-5, f"beta_f1c: h70 mismatch {h70['value']}", failures)
    check(h70["value"] < INV_R0_3, f"beta_f1c: h70 >= 1/r0^3", failures)
    check(h71["status"] == "optimal" and abs(h71["value"] - 34.72666733) < 1e-5, f"beta_f1c: h71 mismatch {h71['value']}", failures)
    check(h71["value"] > INV_R0_3, f"beta_f1c: h71 <= 1/r0^3", failures)

    # 3. Verify saved C_7^3 x H_1 67-IS ys_skew70 + CLARABEL h_{TH(C_9)}
    ys_list = [w for w in data["c73_h1_verified"] if w.get("tag") == "ys_skew70"]
    check(len(ys_list) == 1, f"beta_f1c: expected 1 ys_skew70 witness, got {len(ys_list)}", failures)
    ys = ys_list[0]
    ys_verts = ys["verts"]
    ys_edges = count_edges_c73_prod(ys_verts, H1)
    ys_m = [0] * 9
    for u in ys_verts:
        ys_m[u % 9] += 1
    h_ys = solve_h_TH_gbar(C9, np.array(ys_m, dtype=float))
    check(len(ys_verts) == 67 and len(set(ys_verts)) == 67 and all(0 <= u < 3087 for u in ys_verts), "beta_f1c: ys_skew70 bad size/range", failures)
    check(ys_edges == 0, f"beta_f1c: ys_skew70 has {ys_edges} edges", failures)
    check(ys_m == ys["m"], f"beta_f1c: ys_skew70 fiber profile mismatch {ys_m} vs {ys['m']}", failures)
    check(abs(h_ys["value"] - ys["h_TH_C9"]) < 1e-5, f"beta_f1c: ys_skew70 h mismatch {h_ys['value']} vs {ys['h_TH_C9']}", failures)

    # 4. Verify saved C_7^3 x C_9 133-IS c73c9_dls_2
    c9w = data["c73_c9_best"]
    c9_verts = c9w["verts"]
    c9_edges = count_edges_c73_prod(c9_verts, C9)
    check(c9w["tag"] == "c73c9_dls_2" and len(c9_verts) == 133 and len(set(c9_verts)) == 133, "beta_f1c: c73c9_dls_2 bad size", failures)
    check(all(0 <= u < 3087 for u in c9_verts), "beta_f1c: c73c9_dls_2 vertex out of range", failures)
    check(c9_edges == 0, f"beta_f1c: c73c9_dls_2 has {c9_edges} edges", failures)

    # 5. Verify saved C_7^3 x K_1 297-IS (all 297-IS entries; K_1 = H_1 x C_9, 81 verts)
    K1 = strong_prod(H1, C9)
    k1_297_checks = []
    for w in data["c73_k1_verified"]:
        if w["size"] == 297:
            vs = w["verts"]
            ed = count_edges_c73_prod(vs, K1)
            ok_v = len(vs) == 297 and len(set(vs)) == 297 and all(0 <= u < 27783 for u in vs) and ed == 0
            check(ok_v, f"beta_f1c: K_1 witness {w['tag']} failed (n={len(vs)}, edges={ed})", failures)
            k1_297_checks.append({"tag": w["tag"], "size": len(vs), "nz": len({u % 81 for u in vs}), "edges": ed, "pass": ok_v})
    check(len(k1_297_checks) >= 1, "beta_f1c: no K_1 297-IS witnesses checked", failures)

    return {
        "k4_cliques_verified": k4_ok,
        "q_times_4qinv_eq_4I9": qinv_exact_ok,
        "det_Q": det_Q,
        "N70_h_TH_C9": h70["value"],
        "N70_r0_3_h": R0_3 * h70["value"],
        "N70_lt_inv_r0_3": bool(h70["value"] < INV_R0_3),
        "N71_h_TH_C9": h71["value"],
        "N71_r0_3_h": R0_3 * h71["value"],
        "N71_gt_inv_r0_3": bool(h71["value"] > INV_R0_3),
        "ys_skew70": {
            "size": len(ys_verts),
            "edges": ys_edges,
            "m": ys_m,
            "h_TH_C9_indep": h_ys["value"],
            "h_TH_C9_reported": ys["h_TH_C9"],
            "abs_diff": abs(h_ys["value"] - ys["h_TH_C9"]),
            "r0_3_h": R0_3 * h_ys["value"],
            "min_eig": h_ys["min_eig"],
        },
        "c73c9_dls_2": {"size": len(c9_verts), "edges": c9_edges},
        "c73_k1_297_checks": k1_297_checks,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


# ---------------------------------------------------------------------------
# 3B. Independent checks for alpha_d6_anew_k15_reaudit
# ---------------------------------------------------------------------------

def verify_alpha_d6(failures: list[str]) -> dict[str, Any]:
    t0 = time.perf_counter()
    d = CHUNK14 / "alpha_d6_anew_k15_reaudit"
    reaudit = load_json_strict(d / "reaudit_k31.json")
    tier1 = load_json_strict(d / "tier1_t3_k15.json")
    tier2 = load_json_strict(d / "tier2_t4_k15.json")
    tier3 = load_json_strict(d / "tier3_1p4_k15.json")
    res = load_json_strict(d / "results.json")

    # 1. Independently verify E2_01_sym vs E2_01_orig on real C_7^3 witnesses from chunk8
    # Build the 40 D_4-orbits of (dx, dy, dz) in {0,1,2,3}^3 with dy <= dz
    orb40 = [(a, b, c) for a in range(4) for b in range(4) for c in range(b, 4)]
    orb40_idx = {t: i for i, t in enumerate(orb40)}
    mult40 = []
    for a, b, c in orb40:
        # multiplicity in Z_7^3
        ma = 1 if a == 0 else 2
        mb = 1 if b == 0 else 2
        mc = 1 if c == 0 else 2
        m = ma * mb * mc * (1 if b == c else 2)
        mult40.append(m)
    assert sum(mult40) == 343

    # Also build the 8 D_4-orbits of (dx, dy) with dx <= dy in {0,1,2,3}
    # Wait: the 8 orbits in E2_01 are the 8 non-edge/pair types in {0,1,2,3}^2 with a<=b,
    # excluding (0,0), (0,1), (1,1) -> wait: 10 - 2? Let's enumerate what k31_profiles uses directly
    # Actually we compute the exact independent E2_01 identity on ANY pair (a, b) with 0<=a<=b<=3:
    # For any I subset Z_7^3:
    #   LHS(a,b) = (1/343) * sum_{u,v in I: d(u_1,v_1)=a, d(u_2,v_2)=b, d(u_3,v_3) in {0,1}} 1  (wait: symmetrized over (1,2)!)
    # Check: (1/343) sum_{u,v in I} 1[ {d_x, d_y}={a,b} and d_z in {0,1} ]
    # Notice: for n40[i] = (# ordered pairs (u,v) in I^2 in orbit i) / (343 * mult40[i]),
    # the symmetric count over (a,b) and (b,a) with d_z in {0,1} equals:
    #   sum_{(aa,bb) in {(a,b),(b,a)}} sum_{dz in {0,1}} (1/(343*mult40[i])) * n40_raw[i]
    # Wait, if n40 in LP is normalized as count / (343 * mult40[i])? Let's check using actual witnesses!
    wits_path = CHUNK14.parent / "chunk8/alpha_d6_anew_k31/witnesses_captured.json"
    wits = load_json_strict(wits_path)

    # Check exact E2_01_sym vs E2_01_orig against true 2-layer slab D4-symmetrized C_7^2 pair vectors!
    orb2_8 = [(0, 0), (0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]

    def mult_2d(a: int, b: int) -> int:
        ma = 1 if a == 0 else 2
        mb = 1 if b == 0 else 2
        return ma * mb * (1 if a == b else 2)

    E2_01_sym = np.zeros((8, 40), dtype=float)
    E2_01_orig = np.zeros((8, 40), dtype=float)
    for oi2, (a, b) in enumerate(orb2_8):
        for dz in (0, 1):
            i_orig = orb40_idx[(a, min(b, dz), max(b, dz))]
            E2_01_orig[oi2, i_orig] += 2.0 / (343.0 * mult40[i_orig])
            for aa, bb in ((a, b), (b, a)):
                i_sym = orb40_idx[(aa, min(bb, dz), max(bb, dz))]
                E2_01_sym[oi2, i_sym] += 1.0 / (343.0 * mult40[i_sym])

    max_sym_err = 0.0
    max_orig_err = 0.0
    wit_audit = {}
    for wname, wrec in wits.items():
        coords = [tuple(c) for c in wrec["coords"]]
        # Compute n40 from coords
        n40 = np.zeros(40, dtype=float)
        for u in coords:
            for v in coords:
                dx = min((u[0] - v[0]) % 7, (v[0] - u[0]) % 7)
                dy = min((u[1] - v[1]) % 7, (v[1] - u[1]) % 7)
                dz = min((u[2] - v[2]) % 7, (v[2] - u[2]) % 7)
                if dy > dz:
                    dy, dz = dz, dy
                n40[orb40_idx[(dx, dy, dz)]] += 1.0
        # Independent ground-truth: average over z0 in Z_7 of the D4-symmetrized C_7^2
        # orbit vector of slab S_{z0} = {(x, y) : (x, y, z) in I and z in {z0, z0+1}}
        # AND symmetrically for y0 in Z_7 (axes 0,2)
        gt_d4 = np.zeros(8, dtype=float)
        orb2_idx = {o: i for i, o in enumerate(orb2_8)}
        for axis_drop in (2, 1):
            for t in range(7):
                slab = []
                for c in coords:
                    if c[axis_drop] in (t, (t + 1) % 7):
                        other = c[1] if axis_drop == 2 else c[2]
                        slab.append((c[0], other))
                for u in slab:
                    for v in slab:
                        da = min((u[0] - v[0]) % 7, (v[0] - u[0]) % 7)
                        db = min((u[1] - v[1]) % 7, (v[1] - u[1]) % 7)
                        o = (min(da, db), max(da, db))
                        oi = orb2_idx[o]
                        gt_d4[oi] += 1.0 / (14.0 * 49.0 * mult_2d(o[0], o[1]))
        sym_vec = E2_01_sym @ n40
        orig_vec = E2_01_orig @ n40
        ms = float(np.max(np.abs(sym_vec - gt_d4)))
        mo = float(np.max(np.abs(orig_vec - gt_d4)))
        max_sym_err = max(max_sym_err, ms)
        max_orig_err = max(max_orig_err, mo)
        wit_audit[wname] = {"indep_sym_err": ms, "indep_orig_err": mo}
    check(max_sym_err <= 1e-14, f"alpha_d6: indep E2_01_sym err {max_sym_err} > 1e-14", failures)
    check(max_orig_err > 1e-3, f"alpha_d6: expected buggy E2_01_orig err > 1e-3, got {max_orig_err}", failures)

    # Check reported witness audit in reaudit_k31.json
    rep_max_sym = max(v["e01_sym_err"] for v in reaudit["e2_01_witness_audit"].values())
    rep_max_orig = max(v["e01_orig_err"] for v in reaudit["e2_01_witness_audit"].values())
    check(rep_max_sym <= 1e-14, f"alpha_d6: reported max e01_sym_err {rep_max_sym} > 1e-14", failures)
    check(rep_max_orig > 1e-3, f"alpha_d6: expected buggy orig err > 1e-3, got {rep_max_orig}", failures)

    # 2. Confirm 0/59 Chunk 8 PROVED k=31 profiles used E2_01
    c8_p59 = load_json_strict(CHUNK14.parent / "chunk8/alpha_d6_anew_k31/k31_proved_59.json")
    c8_src = (CHUNK14.parent / "chunk8/alpha_d6_anew_k31/k31_profiles.py").read_text(encoding="utf-8")
    # Also confirm chunk8/alpha_d6_anew_k31/REPORT.md / k31_proved_59.json has pure bnb max_pure & is_count
    check(len(c8_p59) == 59, f"alpha_d6: expected 59 entries in k31_proved_59.json, got {len(c8_p59)}", failures)
    all_bnb = all(("max_pure" in r and "is_count" in r and r["max_pure"] < 0.022992202635787606) for r in c8_p59)
    check(all_bnb, "alpha_d6: not all 59 chunk8 k31_proved_59 entries are exact BnB max_pure < tau", failures)
    check(reaudit["k31_lp_orig_vs_sym_232"]["orig_pruned_lt_tau"] == 0, "alpha_d6: orig LP pruned != 0", failures)
    check(reaudit["k31_lp_orig_vs_sym_232"]["sym_pruned_lt_tau"] == 0, "alpha_d6: sym LP pruned != 0", failures)
    check(reaudit["any_chunk8_to_12_proved_k31_reverted"] is False, "alpha_d6: reverted flag not False", failures)
    # Cross-check c8_proved_bench [1,1,9,1,9,1,9] is in chunk8's 59 (canonicalized under D_7)
    def canon_d7(q: list[int] | tuple[int, ...]) -> tuple[int, ...]:
        qt = tuple(q)
        rots = [qt[i:] + qt[:i] for i in range(7)]
        revs = [r[::-1] for r in rots]
        return min(rots + revs)
    c8_set = {canon_d7(r["q"]) for r in c8_p59}
    check(len(c8_set) == 59, "alpha_d6: chunk8 59 profiles not distinct under D_7", failures)
    check(canon_d7([1, 1, 9, 1, 9, 1, 9]) in c8_set, "alpha_d6: c8_proved_bench not in chunk8 59", failures)

    # 3. Verify all 10 required residual fields across all 8/8 k=31 SDP reconciliation blocks
    sdp_blocks = reaudit["k31_sdp_reconciliation"]
    check(len(sdp_blocks) == 8, f"alpha_d6: expected 8 k=31 SDP blocks, got {len(sdp_blocks)}", failures)
    sdp_checks = []
    for blk in sdp_blocks:
        fin = blk["final"]
        missing = [f for f in REQ_K31_RESID_FIELDS if f not in fin]
        check(len(missing) == 0, f"alpha_d6: {blk['tag']} missing fields {missing}", failures)
        rig_diff = abs(fin["RIG_UB"] - (fin["dual_UB_proj"] + fin["err_bnd"]))
        ok_b = (
            len(missing) == 0
            and fin["minZ_raw"] > 0.0
            and fin["miny_raw"] > 0.0
            and fin["n_proj"] == 0
            and rig_diff < 1e-10
        )
        check(ok_b, f"alpha_d6: {blk['tag']} residual check failed (minZ={fin['minZ_raw']}, miny={fin['miny_raw']}, n_proj={fin['n_proj']}, rig_diff={rig_diff})", failures)
        sdp_checks.append({
            "tag": blk["tag"],
            "RIG_UB": fin["RIG_UB"],
            "dual_plus_err_diff": rig_diff,
            "minZ_raw": fin["minZ_raw"],
            "miny_raw": fin["miny_raw"],
            "n_proj": fin["n_proj"],
            "solver_status": fin["solver_status"],
            "pass": ok_b,
        })

    # 4. Independently enumerate ALL D_7-canonical k=15 profiles (s_i in 0..10 AND s_i + s_{i+1} <= alpha(C_7^2) = 10)
    all_k15: set[tuple[int, ...]] = set()
    def gen(idx: int, rem: int, cur: list[int]) -> None:
        if idx == 6:
            if 0 <= rem <= 10 and (cur[-1] + rem <= 10) and (rem + cur[0] <= 10):
                all_k15.add(canon_d7(cur + [rem]))
            return
        lo = max(0, rem - 10 * (6 - idx))
        hi = min(10, rem)
        for v in range(lo, hi + 1):
            if idx > 0 and cur[-1] + v > 10:
                continue
            cur.append(v)
            gen(idx + 1, rem - v, cur)
            cur.pop()
    gen(0, 15, [])
    check(len(all_k15) == 3276, f"alpha_d6: indep total D_7 k=15 profiles = {len(all_k15)} != 3276", failures)

    # Check accounting: 2333 + 555 + 17 + 36 = 2941, + 335 = 3276
    gb = res["goal_b_k15_profile_closures"]
    check(gb["chunk13_proved_input"] == 2333, "alpha_d6: chunk13_proved_input != 2333", failures)
    check(tier1["newly_pruned_count"] == 555, f"alpha_d6: tier1 newly_pruned != 555 ({tier1['newly_pruned_count']})", failures)
    check(tier2["newly_proved_tier2"] == 17, f"alpha_d6: tier2 newly_proved != 17 ({tier2['newly_proved_tier2']})", failures)
    check(tier3["proved_count"] == 36, f"alpha_d6: tier3 proved != 36 ({tier3['proved_count']})", failures)
    check(2333 + 555 + 17 + 36 == 2941, "alpha_d6: sum mismatch", failures)
    check(gb["total_proved_of_3276"] == 2941 and gb["still_open_count"] == 335, "alpha_d6: total proved/open mismatch", failures)

    # Verify tier2 and tier3 proved sets are subsets of tier1 still_open, pairwise disjoint, and exact complement matches results.json still_open_profiles
    t1_open = {canon_d7(r["prof"]) for r in tier1["still_open"]}
    check(len(t1_open) == len(tier1["still_open"]) == 388, f"alpha_d6: tier1 still_open dup/count {len(t1_open)}/{len(tier1['still_open'])}", failures)

    t2_proved = set()
    if tier2["p4_last"]["proved_below_tau"]:
        t2_proved.add(canon_d7(tier2["p4_last"]["prof"]))
    for r in tier2["consec5_results"]:
        if r["proved_below_tau"]:
            t2_proved.add(canon_d7(r["prof"]))
    for r in tier2["onep4_results"]:
        if r["proved_below_tau"]:
            t2_proved.add(canon_d7(r["prof"]))
    check(len(t2_proved) == 17, f"alpha_d6: tier2 proved unique count {len(t2_proved)} != 17", failures)
    check(t2_proved.issubset(t1_open), "alpha_d6: tier2 proved not subset of tier1 open", failures)

    t3_proved_list = [canon_d7(r["prof"]) for r in tier3["results"] if r["proved_below_tau"]]
    t3_proved = set(t3_proved_list)
    check(len(t3_proved_list) == len(t3_proved) == 36, f"alpha_d6: tier3 proved dup/count {len(t3_proved_list)}/{len(t3_proved)}", failures)
    check(t3_proved.issubset(t1_open), "alpha_d6: tier3 proved not subset of tier1 open", failures)
    check(len(t2_proved & t3_proved) == 0, f"alpha_d6: tier2 & tier3 overlap: {t2_proved & t3_proved}", failures)

    rem_open = t1_open - t2_proved - t3_proved
    rep_open_list = [canon_d7(p) for p in gb["still_open_profiles"]]
    rep_open = set(rep_open_list)
    check(len(rep_open_list) == len(rep_open) == 335, f"alpha_d6: still_open_profiles dup/count {len(rep_open_list)}/{len(rep_open)}", failures)
    check(rem_open == rep_open, "alpha_d6: tier1_open - tier2 - tier3 != still_open_profiles", failures)

    # All 335 open must be 6-layer or 7-layer with max_s <= 6
    nz_counts: dict[int, int] = {}
    max_s_global = 0
    for p in rep_open:
        nz = sum(1 for x in p if x > 0)
        nz_counts[nz] = nz_counts.get(nz, 0) + 1
        max_s_global = max(max_s_global, max(p))
    check(set(nz_counts.keys()) == {6, 7}, f"alpha_d6: open nz layers {nz_counts} != {{6, 7}}", failures)
    check(nz_counts.get(6) == 205 and nz_counts.get(7) == 130, f"alpha_d6: open nz counts {nz_counts}", failures)
    check(max_s_global <= 6, f"alpha_d6: open max_s {max_s_global} > 6", failures)

    return {
        "indep_e201_sym_max_err": max_sym_err,
        "indep_e201_witnesses": wit_audit,
        "reported_e201_sym_max_err": rep_max_sym,
        "reported_e201_orig_max_err": rep_max_orig,
        "chunk8_k31_proved_59_all_bnb": all_bnb,
        "k31_sdp_8_blocks": sdp_checks,
        "k15_indep_total_d7_profiles": len(all_k15),
        "k15_accounting": {"c13": 2333, "t1": 555, "t2": 17, "t3": 36, "proved": 2941, "open": 335, "total": 3276},
        "k15_open_nz_counts": {str(k): v for k, v in sorted(nz_counts.items())},
        "k15_open_max_s": max_s_global,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


# ---------------------------------------------------------------------------
# 3C. Independent checks for alpha_schrijver_globalk
# ---------------------------------------------------------------------------

def build_h_of_uk(c: int, d: int, anchors: list[tuple[int, ...]]) -> tuple[list[tuple[int, ...]], np.ndarray | None, int]:
    """Independently build H(U_k) = C_c^d \\ N[U_k]. Returns (verts, adj_if_small, anchor_edges)."""
    # Check 0 edges in U_k
    anc_edges = 0
    for i in range(len(anchors)):
        for j in range(i + 1, len(anchors)):
            if is_c7_strong_adj_coords(anchors[i], anchors[j], c):
                anc_edges += 1
    anc_set = set(anchors)
    verts: list[tuple[int, ...]] = []
    # For each u in Z_c^d, check if d_Linf(u, a) <= 1 for any a in anchors
    for u in itertools.product(range(c), repeat=d):
        if u in anc_set:
            continue
        in_nb = False
        for a in anchors:
            ok = True
            for x, y in zip(u, a):
                diff = (x - y) % c
                if diff > 1 and diff < c - 1:
                    ok = False
                    break
            if ok:
                in_nb = True
                break
        if not in_nb:
            verts.append(u)
    A = None
    if len(verts) <= 1200:
        nv = len(verts)
        arr = np.array(verts, dtype=np.int16)
        diff = np.abs(arr[:, None, :] - arr[None, :, :])
        cdiff = np.minimum(diff, c - diff)
        adj = (cdiff.max(axis=2) <= 1).astype(np.int8)
        np.fill_diagonal(adj, 0)
        A = adj
    return verts, A, anc_edges


def verify_alpha_schrijver(failures: list[str]) -> dict[str, Any]:
    t0 = time.perf_counter()
    d = CHUNK14 / "alpha_schrijver_globalk"
    res = load_json_strict(d / "results.json")
    cases_by_id = {c["id"]: c for c in res["cases"]}

    # 1. Verify 0 edges of U_k and exact |V(H(U_k))| for the 4 target cases
    target_cases = [
        ("c7_d5_k49_12300_00123", 7, 5, 5880),
        ("c7_d4_k16_03hyp", 7, 4, 1105),
        ("c5_d4_k5_2w1", 5, 4, 328),
        ("c5_d4_k5_1212", 5, 4, 260),
    ]
    uk_checks = {}
    built_adj: dict[str, np.ndarray] = {}
    for cid, c, dim, exp_n in target_cases:
        cinfo = cases_by_id[cid]
        wjson = load_json_strict(d / f"{cid}_theta.json")
        anchors = [tuple(a) for a in wjson["U_anchors"]]
        verts, A, anc_edges = build_h_of_uk(c, dim, anchors)
        ok = (anc_edges == 0) and (len(verts) == exp_n) and (cinfo["n_verts"] == exp_n) and (len(anchors) == len(set(anchors)))
        check(ok, f"alpha_schrijver: {cid} failed (anc_edges={anc_edges}, |V|={len(verts)} vs {exp_n})", failures)
        uk_checks[cid] = {"k": len(anchors), "anchor_edges": anc_edges, "V_indep": len(verts), "V_expected": exp_n, "pass": ok}
        if A is not None:
            built_adj[cid] = A

    # 2. Exact unreduced full-matrix dual-certified SCS on c5_d4_k5_2w1 and c5_d4_k5_1212
    #    (plus explicit 20-IS construction confirming alpha(c5_d4_k5_1212) >= 20 -> exact 20!)
    A_2w1 = built_adj["c5_d4_k5_2w1"]
    th_2w1 = solve_lovasz_unreduced_rigorous(A_2w1, enforce_nonneg=False)
    tp_2w1 = solve_lovasz_unreduced_rigorous(A_2w1, enforce_nonneg=True)
    gap_lb_2w1 = th_2w1["LB"] - tp_2w1["UB"]
    gap_ub_2w1 = th_2w1["UB"] - tp_2w1["LB"]
    check(th_2w1["status"] == "optimal" and abs(th_2w1["value"] - 18.8624) < 1e-3, f"alpha_schrijver: c5_d4_k5_2w1 theta {th_2w1['value']}", failures)
    check(tp_2w1["status"] == "optimal" and abs(tp_2w1["value"] - 18.6299) < 1e-3, f"alpha_schrijver: c5_d4_k5_2w1 thetap {tp_2w1['value']}", failures)
    check(gap_lb_2w1 > 0.23, f"alpha_schrijver: c5_d4_k5_2w1 rigorous sch_gap LB {gap_lb_2w1} <= 0.23", failures)

    A_1212 = built_adj["c5_d4_k5_1212"]
    tp_1212 = solve_lovasz_unreduced_rigorous(A_1212, enforce_nonneg=True)
    check(tp_1212["status"] == "optimal" and abs(tp_1212["value"] - 20.0) < 1e-4, f"alpha_schrijver: c5_d4_k5_1212 thetap {tp_1212['value']}", failures)
    check(tp_1212["LB"] <= 20.0 + 1e-4 and tp_1212["UB"] >= 20.0 - 1e-4 and tp_1212["gap"] < 1e-2, f"alpha_schrijver: c5_d4_k5_1212 rigorous bounds [{tp_1212['LB']}, {tp_1212['UB']}]", failures)
    # Explicit 20-IS in C_5^4 \ N[<(1,2,1,2)>]: <(1,2,0,0),(0,0,1,2)> minus <(1,2,1,2)>
    w12 = load_json_strict(d / "c5_d4_k5_1212_theta.json")
    anc12 = [tuple(a) for a in w12["U_anchors"]]
    v12, _, _ = build_h_of_uk(5, 4, anc12)
    v12_idx = {u: i for i, u in enumerate(v12)}
    I25 = [(a % 5, (2 * a) % 5, b % 5, (2 * b) % 5) for a in range(5) for b in range(5)]
    I20 = [u for u in I25 if u not in set(anc12)]
    i20_ok = len(I20) == 20 and all(u in v12_idx for u in I20) and count_edges_adj(A_1212, [v12_idx[u] for u in I20]) == 0
    check(i20_ok, "alpha_schrijver: explicit 20-IS on c5_d4_k5_1212 invalid", failures)

    # 3. Verify c7_d4_k21_1230_c00024 == (C_7^3 \ N[<(1,2,3)>]) x C_7 vertex/edge isomorphism
    w21 = load_json_strict(d / "c7_d4_k21_1230_c00024_theta.json")
    anc21 = [tuple(a) for a in w21["U_anchors"]]
    v21, A21, e21 = build_h_of_uk(7, 4, anc21)
    assert A21 is not None
    # Build (C_7^3 \ N[<(1,2,3)>]) x C_7 directly
    anc_3 = [(t % 7, (2 * t) % 7, (3 * t) % 7) for t in range(7)]
    v3, A3, e3 = build_h_of_uk(7, 3, anc_3)
    assert A3 is not None
    A_prod = strong_prod(A3, cycle_adj(7))
    # Explicit coordinate bijection check: v21 == v3 x Z_7 directly (same vertex ordering)!
    prod_verts = [u + (w,) for u in v3 for w in range(7)]
    exact_eq_set = (set(v21) == set(prod_verts))
    # Map v21 into prod_verts ordering and compare adjacency matrices identically
    v21_idx = {u: i for i, u in enumerate(v21)}
    perm = [v21_idx[u] for u in prod_verts]
    adj_iso = bool(np.array_equal(A21[np.ix_(perm, perm)], A_prod))
    check(e21 == 0 and e3 == 0 and exact_eq_set and adj_iso, f"alpha_schrijver: c7_d4_k21 isomorphism failed (eq_set={exact_eq_set}, adj_iso={adj_iso})", failures)

    # 4. Spot-check c7_d5_k49_12300_00123 raw primal/dual witness JSONs
    k49_checks = {}
    for mode in ("theta", "thetap"):
        wj = load_json_strict(d / f"c7_d5_k49_12300_00123_{mode}.json")
        req_keys = ("id", "n", "U_anchors", "best_rigorous_LB", "best_rigorous_UB", "certified_primal_residuals", "verified_primal", "verified_dual", "witness_y_ne_nonzero", "witness_w_e")
        missing = [k for k in req_keys if k not in wj]
        vp = wj["verified_primal"]
        vd = wj["verified_dual"]
        y_ne = wj["witness_y_ne_nonzero"]
        w_e = wj["witness_w_e"]
        # Check finite & y_ne >= 0 for thetap
        y_vals = [float(item[1]) for item in y_ne]
        all_fin = (
            all(math.isfinite(x) for x in y_vals)
            and all(math.isfinite(float(x)) for x in w_e)
            and math.isfinite(float(wj["best_rigorous_LB"]))
            and math.isfinite(float(wj["best_rigorous_UB"]))
        )
        min_y = min(y_vals) if y_vals else 0.0
        y_nonneg_ok = (min_y >= 0.0) and (float(vd["y_min"]) >= 0.0)
        tr_val = float(vp["trace"])
        tr_err = float(vp["trace_err"])
        e_res = float(vp["e_max_abs"])
        lam_min = float(vp["lam_min"])
        min_ne_ok = (float(vp["min_ne"]) >= 0.0) if mode == "thetap" else True
        lb_match = abs(float(vp["recomputed_LB"]) - float(wj["best_rigorous_LB"])) < 1e-10
        ub_match = abs(float(vd["recomputed_UB"]) - float(wj["best_rigorous_UB"])) < 1e-10
        ok_m = (
            len(missing) == 0
            and all_fin
            and y_nonneg_ok
            and tr_err < 1e-12
            and e_res < 1e-12
            and lam_min >= -1e-12
            and min_ne_ok
            and lb_match
            and ub_match
            and wj["best_rigorous_LB"] <= wj["best_rigorous_UB"]
        )
        check(ok_m, f"alpha_schrijver: k49 {mode} witness failed (missing={missing}, tr_err={tr_err}, e_res={e_res}, lam_min={lam_min}, min_y={min_y}, min_ne={vp['min_ne']})", failures)
        k49_checks[mode] = {
            "LB": wj["best_rigorous_LB"],
            "UB": wj["best_rigorous_UB"],
            "trace": tr_val,
            "trace_err": tr_err,
            "e_max_abs": e_res,
            "lam_min": lam_min,
            "min_ne": vp["min_ne"],
            "min_y": min_y,
            "n_y_ne_entries": len(y_vals),
            "n_w_e_entries": len(w_e),
            "all_finite": all_fin,
            "lb_matches_verified_primal": lb_match,
            "ub_matches_verified_dual": ub_match,
            "pass": ok_m,
        }
    k49_sch_lb = k49_checks["theta"]["LB"] - k49_checks["thetap"]["UB"]
    check(k49_sch_lb > 2.69, f"alpha_schrijver: k49 sch_gap LB {k49_sch_lb} <= 2.69", failures)

    return {
        "uk_checks": uk_checks,
        "c5_d4_k5_2w1_unreduced": {"theta": th_2w1, "thetap": tp_2w1, "sch_gap_LB": gap_lb_2w1, "sch_gap_UB": gap_ub_2w1, "sch_gap_val": th_2w1["value"] - tp_2w1["value"]},
        "c5_d4_k5_1212_unreduced": {"thetap": tp_1212, "total_drop": tp_1212["value"] - 20.0, "explicit_20_IS_valid": i20_ok},
        "c7_d4_k21_isomorphism": {"V": len(v21), "anc_edges_4d": e21, "anc_edges_3d": e3, "exact_vertex_set_eq": exact_eq_set, "exact_adj_isomorphic": adj_iso},
        "c7_d5_k49_witness_spotcheck": k49_checks,
        "c7_d5_k49_sch_gap_LB": k49_sch_lb,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


# ---------------------------------------------------------------------------
# 3D. Independent checks for beta_asym_new_axiom
# ---------------------------------------------------------------------------

def verify_beta_asym(failures: list[str]) -> dict[str, Any]:
    t0 = time.perf_counter()
    res = load_json_strict(CHUNK14 / "beta_asym_new_axiom/results.json")
    m1 = res["mechanism_1_h8_co_contraction"]
    H8 = build_h8()
    C7 = cycle_adj(7)
    C5 = cycle_adj(5)
    H1 = build_h1_cbar9()
    K1 = strong_prod(H1, cycle_adj(9))

    # 1. Verify f = [0,4,6,3,1,5,5,2] is a valid co-homomorphism Hbar_8 -> Cbar_7
    # i.e. for every u != v with H8[u,v] == 0, either f[u] == f[v] or C7[f[u], f[v]] == 0
    f = [0, 4, 6, 3, 1, 5, 5, 2]
    H8_bar = comp_adj(H8)
    C7_bar = comp_adj(C7)
    cohom_violations = 0
    for u in range(8):
        for v in range(u + 1, 8):
            if H8_bar[u, v] == 1:
                if f[u] != f[v] and C7_bar[f[u], f[v]] != 1:
                    cohom_violations += 1
    # Pushforward f_*(y_1)_5 = y_1[5] + y_1[6] = 2.0 > 1.0
    # Note: y_1 = 0.5 * 1_{1,5,6} + 0.5 * 1_{2,5,6} where {1,5,6} and {2,5,6} are BOTH K_3 cliques in H_8
    # (i.e. independent sets of Hbar_8), so y_1 in STAB(Hbar_8) <= TH(Hbar_8) holds EXACTLY!
    y1 = np.array([0.0, 0.5, 0.5, 0.0, 0.0, 1.0, 1.0, 0.0], dtype=float)
    h_y1 = solve_h_TH_gbar(H8_bar, np.ones(8))
    push_v5 = float(y1[5] + y1[6])
    # Exact algebraic PSD certificate M = 0.5 * vA vA^T + 0.5 * vB vB^T in exact TH(Hbar_8)
    vA = np.array([1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0])
    vB = np.array([1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0])
    M_exact = 0.5 * np.outer(vA, vA) + 0.5 * np.outer(vB, vB)
    k3_a_ok = all(H8[i, j] == 1 for i, j in itertools.combinations((1, 5, 6), 2))
    k3_b_ok = all(H8[i, j] == 1 for i, j in itertools.combinations((2, 5, 6), 2))
    m_zeros_ok = all(M_exact[i + 1, j + 1] == 0.0 for i in range(8) for j in range(i + 1, 8) if H8_bar[i, j] == 1)
    m_diag_ok = bool(M_exact[0, 0] == 1.0 and np.allclose(M_exact[0, 1:], y1) and np.allclose(np.diag(M_exact)[1:], y1))
    m_psd_ok = bool(float(np.linalg.eigvalsh(M_exact).min()) >= -1e-15)
    y1_in_TH = bool(k3_a_ok and k3_b_ok and m_zeros_ok and m_diag_ok and m_psd_ok)
    check(cohom_violations == 0, f"beta_asym: cohom f violations = {cohom_violations}", failures)
    check(y1_in_TH and push_v5 == 2.0, f"beta_asym: y1 in TH={y1_in_TH}, push_v5={push_v5}", failures)

    # 2. Verify 0 edges on saved witnesses: H8^3=33, H8xC7^2=33, H8^2xC7=33, H8^2xC5=23, H8xK1=27
    hp = m1["higher_products"]
    witness_checks = {}
    specs = [
        ("H8^3_size", strong_prod(strong_prod(H8, H8), H8), 33),
        ("H8xC7^2_size", strong_prod(strong_prod(H8, C7), C7), 33),
        ("H8^2xC7_size", strong_prod(strong_prod(H8, H8), C7), 33),
        ("H8^2xC5_size", strong_prod(strong_prod(H8, H8), C5), 23),
    ]
    for tag, A_prod, exp_sz in specs:
        vs = hp[tag]["witness_verts"]
        ed = count_edges_adj(A_prod, vs)
        ok = (len(vs) == exp_sz) and (ed == 0)
        check(ok, f"beta_asym: {tag} failed (len={len(vs)}, edges={ed})", failures)
        witness_checks[tag] = {"n_prod": A_prod.shape[0], "size": len(vs), "edges": ed, "pass": ok}

    # H8 x K1 (648 verts) — check edges directly by factoring u = h*81 + k without building 648^2 dense if fast; 648^2 is tiny too!
    vs_k1 = m1["H8_x_G_exact"]["K_1"]["witness_verts"]
    ed_k1 = 0
    for i in range(len(vs_k1)):
        h1, k1 = divmod(vs_k1[i], 81)
        for j in range(i + 1, len(vs_k1)):
            h2, k2 = divmod(vs_k1[j], 81)
            if (h1 == h2 or H8[h1, h2] == 1) and (k1 == k2 or K1[k1, k2] == 1):
                ed_k1 += 1
    ok_k1 = (len(vs_k1) == 27) and (len(set(vs_k1)) == 27) and (ed_k1 == 0)
    check(ok_k1, f"beta_asym: H8xK1 failed (len={len(vs_k1)}, edges={ed_k1})", failures)
    witness_checks["H8xK1"] = {"n_prod": 648, "size": len(vs_k1), "edges": ed_k1, "pass": ok_k1}

    # 3. Exact HiGHS MILP (NO time limit!) on H_8 x C_7^2 for m = [0, 3, 0, 7, 7, 3, 4, 3]
    target_m = [0, 3, 0, 7, 7, 3, 4, 3]
    active_u = [u for u in range(8) if target_m[u] > 0]
    # Note: vertex u=4 has target_m[4]=7, and in C_7^2 there are 49 vertices; Z_7^2 is transitive so pin (0,0) in fiber u=4!
    # Variable ordering: (u, p) for u in active_u, p in 0..48 -> 6 * 49 = 294 binary vars
    nvars = len(active_u) * 49
    var_idx = {(u, p): ui * 49 + p for ui, u in enumerate(active_u) for p in range(49)}
    C72 = strong_prod(C7, C7)
    rows_a: list[int] = []
    cols_a: list[int] = []
    data_a: list[float] = []
    lbs: list[float] = []
    ubs: list[float] = []
    row = 0
    # Fiber equality constraints
    for u in active_u:
        for p in range(49):
            rows_a.append(row)
            cols_a.append(var_idx[(u, p)])
            data_a.append(1.0)
        lbs.append(float(target_m[u]))
        ubs.append(float(target_m[u]))
        row += 1
    # Pin (u=4, p=0) == 1 by Z_7^2 transitivity
    rows_a.append(row)
    cols_a.append(var_idx[(4, 0)])
    data_a.append(1.0)
    lbs.append(1.0)
    ubs.append(1.0)
    row += 1
    # Clique constraints: for every maximal clique (here: 2x2 torus squares in C_7^2) and every clique in H_8[active_u]
    # Enumerate maximal cliques of H_8[active_u]
    adj_u = {u: {v for v in active_u if H8[u, v] == 1} for u in active_u}
    cliques_u: list[tuple[int, ...]] = []
    def bk(R: set[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            cliques_u.append(tuple(sorted(R)))
            return
        for v in list(P):
            bk(R | {v}, P & adj_u[v], X & adj_u[v])
            P.remove(v)
            X.add(v)
    bk(set(), set(active_u), set())
    # All 49 2x2 squares in C_7^2 (every maximal clique of C_7^2 is a 2x2 square!)
    squares = []
    for x in range(7):
        for y in range(7):
            squares.append([x * 7 + y, x * 7 + ((y + 1) % 7), ((x + 1) % 7) * 7 + y, ((x + 1) % 7) * 7 + ((y + 1) % 7)])
    for cu in cliques_u:
        for sq in squares:
            for u in cu:
                for p in sq:
                    rows_a.append(row)
                    cols_a.append(var_idx[(u, p)])
                    data_a.append(1.0)
            lbs.append(-np.inf)
            ubs.append(1.0)
            row += 1
    A_milp = csc_matrix((data_a, (rows_a, cols_a)), shape=(row, nvars))
    t_m0 = time.perf_counter()
    milp_res = milp(
        c=np.zeros(nvars),
        integrality=np.ones(nvars),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(A_milp, lbs, ubs),
        options={"presolve": True},  # NO time limit!
    )
    dt_milp = time.perf_counter() - t_m0
    check(milp_res.status == 2, f"beta_asym: HiGHS MILP status={milp_res.status} != 2 (Infeasible)", failures)

    # 4. Thm 2F nilpotent K_2 u K_1 witness B = [[1,sqrt(2),1],[-sqrt(2),1,1],[1,1,1]]
    s2 = math.sqrt(2.0)
    B = np.array([[1.0, s2, 1.0], [-s2, 1.0, 1.0], [1.0, 1.0, 1.0]], dtype=float)
    N = B - np.eye(3)
    N3 = N @ N @ N
    n3_norm = float(np.linalg.norm(N3, ord="fro"))
    eigs = np.linalg.eigvals(B)
    rho = float(np.max(np.abs(eigs)))
    check(n3_norm < 1e-14 and abs(rho - 1.0) < 1e-5, f"beta_asym: Thm 2F failed (||N^3||={n3_norm}, rho={rho})", failures)

    # 5. rank_{F_7}(P(x-y)) = 5 on C_7 (polynomial P(t) = prod_{s in S} (t - s) over F_7, S = {2,3,4,5})
    def gf7_rank(M: np.ndarray) -> int:
        A = (M % 7).astype(np.int64).copy()
        nr, nc = A.shape
        r = 0
        for col in range(nc):
            piv = None
            for i in range(r, nr):
                if A[i, col] % 7 != 0:
                    piv = i
                    break
            if piv is None:
                continue
            A[[r, piv]] = A[[piv, r]]
            inv = pow(int(A[r, col]), -1, 7)
            A[r] = (A[r] * inv) % 7
            for i in range(nr):
                if i != r and A[i, col] != 0:
                    A[i] = (A[i] - A[i, col] * A[r]) % 7
            r += 1
        return r

    S_c7 = [2, 3, 4, 5]
    M_c7 = np.zeros((7, 7), dtype=np.int64)
    for x in range(7):
        for y in range(7):
            t = (x - y) % 7
            val = 1
            for s in S_c7:
                val = (val * (t - s)) % 7
            M_c7[x, y] = val
    rk_c7 = gf7_rank(M_c7)
    # Also check M_c7 is 0 on non-edges and nonzero on diag
    c7_poly_ok = bool(all(M_c7[x, x] != 0 for x in range(7)) and all(M_c7[x, y] == 0 for x in range(7) for y in range(7) if x != y and C7[x, y] == 0))
    check(c7_poly_ok and rk_c7 == 5, f"beta_asym: rank_F7(P(x-y))={rk_c7} != 5 (poly_ok={c7_poly_ok})", failures)

    return {
        "cohom_H8_to_C7_violations": cohom_violations,
        "y1_in_TH_Hbar8": y1_in_TH,
        "pushforward_f_star_y1_v5": push_v5,
        "h_TH_Hbar8_of_1_8_indep": h_y1["value"],
        "witness_checks": witness_checks,
        "highs_milp_03077343": {
            "nvars": nvars,
            "nrows": row,
            "n_h8_cliques": len(cliques_u),
            "status": int(milp_res.status),
            "message": str(milp_res.message),
            "runtime_s": round(dt_milp, 3),
        },
        "thm2f_nilpotent": {"norm_N3_fro": n3_norm, "spectral_radius": rho},
        "rank_F7_P_x_minus_y_C7": {"rank": rk_c7, "poly_valid": c7_poly_ok},
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def main() -> int:
    t_start = time.perf_counter()
    failures: list[str] = []

    print("[1/6] Hygiene & isolation audit...", flush=True)
    hygiene = audit_hygiene(failures)
    print(f"  JSON={hygiene['json_files_checked']}, py={hygiene['py_files_compiled']}, failures={len(failures)}", flush=True)

    print("[2/6] Isolated --verify-only runs...", flush=True)
    verify_only = run_verify_only(failures)
    for t, r in verify_only.items():
        print(f"  {t}: rc={r['rc']}, {r['runtime_s']:.2f}s, sha_unchanged={r['sha256_unchanged']}", flush=True)

    print("[3/6] Independent checks: beta_f1c_c73xk1...", flush=True)
    f1c = verify_beta_f1c(failures)
    print(f"  done in {f1c['elapsed_s']:.2f}s (N70={f1c['N70_h_TH_C9']:.6f}, N71={f1c['N71_h_TH_C9']:.6f}, ys_h={f1c['ys_skew70']['h_TH_C9_indep']:.6f})", flush=True)

    print("[4/6] Independent checks: alpha_d6_anew_k15_reaudit...", flush=True)
    ad6 = verify_alpha_d6(failures)
    print(f"  done in {ad6['elapsed_s']:.2f}s (sym_err={ad6['indep_e201_sym_max_err']:.2e}, k15={ad6['k15_accounting']})", flush=True)

    print("[5/6] Independent checks: alpha_schrijver_globalk...", flush=True)
    sch = verify_alpha_schrijver(failures)
    print(f"  done in {sch['elapsed_s']:.2f}s (2w1 gap=[{sch['c5_d4_k5_2w1_unreduced']['sch_gap_LB']:.6f}, {sch['c5_d4_k5_2w1_unreduced']['sch_gap_UB']:.6f}], k21_iso={sch['c7_d4_k21_isomorphism']['exact_adj_isomorphic']})", flush=True)

    print("[6/6] Independent checks: beta_asym_new_axiom...", flush=True)
    bas = verify_beta_asym(failures)
    print(f"  done in {bas['elapsed_s']:.2f}s (HiGHS status={bas['highs_milp_03077343']['status']} in {bas['highs_milp_03077343']['runtime_s']:.2f}s)", flush=True)

    total_s = time.perf_counter() - t_start
    report = {
        "team": "Gamma-Verifier",
        "chunk": 14,
        "overall_pass": len(failures) == 0,
        "failures": failures,
        "total_runtime_s": round(total_s, 3),
        "hygiene_audit": hygiene,
        "verify_only_runs": verify_only,
        "beta_f1c_c73xk1": f1c,
        "alpha_d6_anew_k15_reaudit": ad6,
        "alpha_schrijver_globalk": sch,
        "beta_asym_new_axiom": bas,
    }
    out_path = HERE / "gamma_chunk14_report.json"
    out_path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\nOVERALL: {'PASS' if len(failures) == 0 else 'FAIL'} ({len(failures)} failures) in {total_s:.2f}s", flush=True)
    if failures:
        for fl in failures:
            print("  FAILURE:", fl, flush=True)
    return 0 if len(failures) == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
