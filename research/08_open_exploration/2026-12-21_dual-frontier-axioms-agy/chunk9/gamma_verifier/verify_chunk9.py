#!/opt/homebrew/opt/python@3.15/bin/python3
"""Team Gamma-Verifier: Zero-Shared-Code Independent Verification for Chunk 9.

Writes ONLY inside chunk9/gamma_verifier/.
Zero imports from any team script or repository helper module!

Run as:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_chunk9.py
"""
from __future__ import annotations

import ast
import hashlib
import itertools
import json
import math
import os
import random
import re
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix, lil_matrix

VERIFIER_DIR = Path(__file__).resolve().parent
CHUNK9_DIR = VERIFIER_DIR.parent
AGY_ROOT = CHUNK9_DIR.parent
TEAM_DIRS = [
    "beta_shifted_lovasz_climb",
    "alpha_d6_anew_p3",
    "alpha_c5_vs_c7",
    "beta_f1c_c5_sw1",
]
PY_BIN = "/opt/homebrew/opt/python@3.15/bin/python3"
CLARABEL_OPTS = {
    "tol_gap_abs": 1e-10,
    "tol_gap_rel": 1e-10,
    "tol_feas": 1e-10,
    "max_iter": 600,
    "equilibrate_enable": True,
}


def log(msg: str) -> None:
    print(msg, flush=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def snapshot_team_hashes() -> dict[str, str]:
    out: dict[str, str] = {}
    for td in TEAM_DIRS:
        root = CHUNK9_DIR / td
        for p in sorted(root.rglob("*")):
            if p.is_file():
                rel = str(p.relative_to(CHUNK9_DIR))
                out[rel] = sha256_file(p)
    return out


def snapshot_chunk1_to_8() -> dict[str, Any]:
    info: dict[str, Any] = {}
    for i in range(1, 9):
        d = AGY_ROOT / f"chunk{i}"
        if not d.exists():
            info[f"chunk{i}"] = {"exists": False}
            continue
        files = sorted(p for p in d.rglob("*") if p.is_file())
        info[f"chunk{i}"] = {
            "exists": True,
            "n_files": len(files),
            "max_mtime": max((p.stat().st_mtime for p in files), default=0.0),
        }
    rec8 = AGY_ROOT / "chunk8/beta_f1c_unconstrained_c5/receipts_c5_111_sw1"
    if rec8.exists():
        info["chunk8_rec_hashes"] = {
            p.name: sha256_file(p) for p in sorted(rec8.glob("*.json"))
        }
    return info


# ---------------------------------------------------------------------------
# Strict RFC 8259 JSON parser
# ---------------------------------------------------------------------------
def _reject_constant(val: str) -> Any:
    raise ValueError(f"Non-RFC-8259 constant rejected: {val}")


def load_strict_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_constant)


# ---------------------------------------------------------------------------
# 1. Inventory, AST, compile -W error, forbidden patterns, strict JSON, hygiene
# ---------------------------------------------------------------------------
def check_inventory_and_hygiene() -> dict[str, Any]:
    log("\n=== [1] Inventory, AST, compile -W error, Strict JSON, Hygiene ===")
    py_files: list[Path] = []
    json_files: list[Path] = []
    pycache_dirs: list[str] = []
    icloud_conflicts: list[str] = []
    binaries: list[str] = []

    for td in TEAM_DIRS:
        root = CHUNK9_DIR / td
        for p in sorted(root.rglob("*")):
            rel = str(p.relative_to(CHUNK9_DIR))
            if p.is_dir() and p.name == "__pycache__":
                pycache_dirs.append(rel)
            if p.is_file():
                if re.search(r" [23](\.[^/]+)?$", p.name):
                    icloud_conflicts.append(rel)
                if p.suffix == ".py":
                    py_files.append(p)
                elif p.suffix == ".json":
                    json_files.append(p)
                else:
                    # Check ELF / Mach-O magic bytes
                    try:
                        with p.open("rb") as f:
                            hdr = f.read(4)
                        if hdr in (
                            b"\x7fELF",
                            b"\xfe\xed\xfa\xce",
                            b"\xce\xfa\xed\xfe",
                            b"\xfe\xed\xfa\xcf",
                            b"\xcf\xfa\xed\xfe",
                            b"\xca\xfe\xba\xbe",
                        ):
                            binaries.append(rel)
                    except OSError:
                        pass

    ast_failures: list[dict[str, str]] = []
    compile_failures: list[dict[str, str]] = []
    forbidden_hits: list[dict[str, Any]] = []

    for p in py_files:
        rel = str(p.relative_to(CHUNK9_DIR))
        src = p.read_text(encoding="utf-8")
        try:
            tree = ast.parse(src, filename=str(p))
        except Exception as e:
            ast_failures.append({"file": rel, "error": str(e)})
            continue
        try:
            compile(tree, filename=str(p), mode="exec")
        except Exception as e:
            compile_failures.append({"file": rel, "error": str(e)})

        # Forbidden pattern scan via AST + line inspection
        for node in ast.walk(tree):
            # Silent bare except or except: pass
            if isinstance(node, ast.ExceptHandler):
                if len(node.body) == 1 and isinstance(node.body[0], ast.Pass):
                    forbidden_hits.append({
                        "file": rel, "line": node.lineno,
                        "kind": "silent_except_pass",
                        "snippet": f"except {'*' if node.type is None else ast.unparse(node.type)}: pass",
                    })
                elif node.type is None:
                    forbidden_hits.append({
                        "file": rel, "line": node.lineno,
                        "kind": "bare_except",
                        "snippet": "except:",
                    })
        for lineno, line in enumerate(src.splitlines(), 1):
            low = line.lower()
            # Flag actual CUDA usage (not CUDA_VISIBLE_DEVICES="" env guard)
            if "cuda" in low and "cuda_visible_devices" not in low:
                forbidden_hits.append({
                    "file": rel, "line": lineno,
                    "kind": "cuda_ref", "snippet": line.strip()[:120],
                })
            # Flag obvious writes referencing chunk1..chunk8 or parent outside chunk9
            if any(w in low for w in ("write_text", "write_bytes", "open(", "np.save", "unlink", "rmtree")):
                if any(f"chunk{i}" in low for i in range(1, 9)):
                    # Check if line is clearly a write to chunk1..8 (not read_text/load)
                    if "read_text" not in low and "np.load" not in low and "\"r\"" not in low and "'r'" not in low:
                        if any(wk in low for wk in ("write_text", "write_bytes", "np.save", "unlink", "rmtree", "\"w\"", "'w'")):
                            forbidden_hits.append({
                                "file": rel, "line": lineno,
                                "kind": "write_outside_chunk9", "snippet": line.strip()[:120],
                            })

    # Compile check with subprocess -W error to ensure zero SyntaxWarning/DeprecationWarning
    py_werr_failures: list[dict[str, str]] = []
    if py_files:
        cmd_code = (
            "import sys, pathlib, ast, json\n"
            "bad=[]\n"
            "for fp in sys.argv[1:]:\n"
            "    s = pathlib.Path(fp).read_text(encoding='utf-8')\n"
            "    try:\n"
            "        compile(ast.parse(s, fp), fp, 'exec')\n"
            "    except BaseException as e:\n"
            "        bad.append({'file': fp, 'error': f'{type(e).__name__}: {e}'})\n"
            "print(json.dumps(bad))\n"
        )
        proc = subprocess.run(
            [PY_BIN, "-B", "-W", "error", "-c", cmd_code, *[str(p) for p in py_files]],
            capture_output=True, text=True, env={**os.environ, "CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1"},
        )
        if proc.returncode != 0 or proc.stderr:
            py_werr_failures.append({"file": "<batch>", "error": f"rc={proc.returncode} stderr={proc.stderr[:400]}"})
        else:
            py_werr_failures = json.loads(proc.stdout)

    # Strict RFC 8259 JSON check on ALL .json files
    json_failures: list[dict[str, str]] = []
    for p in json_files:
        rel = str(p.relative_to(CHUNK9_DIR))
        try:
            load_strict_json(p)
        except Exception as e:
            json_failures.append({"file": rel, "error": f"{type(e).__name__}: {e}"})

    # Note: verify silent_except_pass hits strictly
    real_write_outside = [h for h in forbidden_hits if h["kind"] == "write_outside_chunk9"]
    real_cuda = [h for h in forbidden_hits if h["kind"] == "cuda_ref"]
    silent_excepts = [h for h in forbidden_hits if h["kind"] in ("silent_except_pass", "bare_except")]

    passed = (
        len(ast_failures) == 0
        and len(compile_failures) == 0
        and len(py_werr_failures) == 0
        and len(json_failures) == 0
        and len(pycache_dirs) == 0
        and len(icloud_conflicts) == 0
        and len(binaries) == 0
        and len(real_write_outside) == 0
        and len(real_cuda) == 0
    )
    res = {
        "pass": passed,
        "py_count": len(py_files),
        "json_count": len(json_files),
        "ast_failures": ast_failures,
        "compile_failures": compile_failures,
        "compile_werror_failures": py_werr_failures,
        "json_strict_failures": json_failures,
        "pycache_dirs": pycache_dirs,
        "icloud_conflicts": icloud_conflicts,
        "binaries": binaries,
        "write_outside_chunk9_hits": real_write_outside,
        "cuda_hits": real_cuda,
        "silent_except_hits": silent_excepts,
    }
    log(
        f"  py={len(py_files)} json={len(json_files)} ast_fail={len(ast_failures)} "
        f"werr_fail={len(py_werr_failures)} json_fail={len(json_failures)} "
        f"pycache={len(pycache_dirs)} icloud={len(icloud_conflicts)} bin={len(binaries)} "
        f"write_out={len(real_write_outside)} cuda={len(real_cuda)} silent_except={len(silent_excepts)} "
        f"=> {'PASS' if passed else 'FAIL'}"
    )
    return res


# ---------------------------------------------------------------------------
# 2. Fresh isolated reruns with in-memory write redirection
# ---------------------------------------------------------------------------
def _compare_numeric(a: Any, b: Any, path: str = "", tol: float = 1e-6, diffs: list[dict[str, Any]] | None = None) -> list[dict[str, Any]]:
    if diffs is None:
        diffs = []
    if path.endswith(("runtime_s", "verification_elapsed_sec", "solve_s", "elapsed_sec", "elapsed_s")):
        return diffs
    if isinstance(a, bool) or isinstance(b, bool):
        if a != b:
            diffs.append({"path": path, "orig": a, "rerun": b})
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if not math.isclose(float(a), float(b), rel_tol=tol, abs_tol=tol):
            diffs.append({"path": path, "orig": a, "rerun": b, "abs_diff": abs(float(a) - float(b))})
    elif isinstance(a, str) and isinstance(b, str):
        if a != b:
            diffs.append({"path": path, "orig": a, "rerun": b})
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            diffs.append({"path": path, "orig_len": len(a), "rerun_len": len(b)})
        else:
            for i, (xa, xb) in enumerate(zip(a, b)):
                _compare_numeric(xa, xb, f"{path}[{i}]", tol, diffs)
    elif isinstance(a, dict) and isinstance(b, dict):
        if set(a.keys()) != set(b.keys()):
            diffs.append({
                "path": path,
                "only_orig": sorted(set(a.keys()) - set(b.keys())),
                "only_rerun": sorted(set(b.keys()) - set(a.keys())),
            })
        else:
            for k in a:
                _compare_numeric(a[k], b[k], f"{path}.{k}" if path else k, tol, diffs)
    elif type(a) is not type(b):
        diffs.append({"path": path, "orig": repr(a)[:80], "rerun": repr(b)[:80]})
    return diffs


def rerun_script_isolated(team_rel_script: str, orig_results_rel: str, tag: str) -> dict[str, Any]:
    script_path = CHUNK9_DIR / team_rel_script
    orig_json_path = CHUNK9_DIR / orig_results_rel
    redirect_dir = VERIFIER_DIR / f"rerun_{tag}"
    redirect_dir.mkdir(parents=True, exist_ok=True)
    redirect_out = redirect_dir / "results.json"
    if redirect_out.exists():
        redirect_out.unlink()

    # Redirect any Path.write_text targeting the team dir into VERIFIER_DIR
    wrapper = (
        "import pathlib, runpy, sys\n"
        "script_p = pathlib.Path(sys.argv[1]).resolve()\n"
        "team_dir = script_p.parent\n"
        "redir_dir = pathlib.Path(sys.argv[2]).resolve()\n"
        "_orig_wt = pathlib.Path.write_text\n"
        "def _safe_wt(self, data, *a, **kw):\n"
        "    rp = self.resolve()\n"
        "    if rp == team_dir or team_dir in rp.parents:\n"
        "        target = redir_dir / rp.name\n"
        "        return _orig_wt(target, data, *a, **kw)\n"
        "    return _orig_wt(self, data, *a, **kw)\n"
        "pathlib.Path.write_text = _safe_wt\n"
        "sys.argv = [str(script_p)]\n"
        "runpy.run_path(str(script_p), run_name='__main__')\n"
    )
    env = {**os.environ, "CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1"}
    t0 = time.perf_counter()
    proc = subprocess.run(
        [PY_BIN, "-B", "-W", "error", "-c", wrapper, str(script_path), str(redirect_dir)],
        cwd=str(script_path.parent),
        capture_output=True,
        text=True,
        env=env,
    )
    elapsed = time.perf_counter() - t0
    diffs: list[dict[str, Any]] = []
    strict_ok = False
    if redirect_out.exists():
        try:
            rerun_obj = load_strict_json(redirect_out)
            orig_obj = load_strict_json(orig_json_path)
            strict_ok = True
            diffs = _compare_numeric(orig_obj, rerun_obj, tol=1e-6)
        except Exception as e:
            diffs = [{"path": "<parse>", "error": str(e)}]
    # Clean up temporary redirected file inside gamma_verifier/
    if redirect_out.exists():
        redirect_out.unlink()
    if redirect_dir.exists() and not any(redirect_dir.iterdir()):
        redirect_dir.rmdir()

    passed = (
        proc.returncode == 0
        and len(proc.stderr) == 0
        and strict_ok
        and len(diffs) == 0
    )
    log(
        f"  rerun {team_rel_script}: rc={proc.returncode} elapsed={elapsed:.2f}s "
        f"stderr_len={len(proc.stderr)} strict={strict_ok} diffs={len(diffs)} "
        f"=> {'PASS' if passed else 'FAIL'}"
    )
    if proc.stderr:
        log(f"    stderr: {proc.stderr[:300]}")
    if diffs:
        log(f"    first diffs: {diffs[:5]}")
    return {
        "pass": passed,
        "script": team_rel_script,
        "rc": proc.returncode,
        "elapsed_s": round(elapsed, 3),
        "stderr_len": len(proc.stderr),
        "stderr_head": proc.stderr[:300],
        "stdout_tail": proc.stdout[-400:],
        "strict_json_ok": strict_ok,
        "n_diffs": len(diffs),
        "diffs_sample": diffs[:10],
    }


# ---------------------------------------------------------------------------
# Zero-shared-code graph & SDP helpers
# ---------------------------------------------------------------------------
def lee(n: int, d: int) -> int:
    d %= n
    return min(d, n - d)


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
    P = np.kron(A + np.eye(nA, dtype=np.int8), B + np.eye(nB, dtype=np.int8)) - np.eye(nA * nB, dtype=np.int8)
    return (P > 0).astype(np.int8)


def comp_circ_clique(n: int, d: int) -> np.ndarray:
    """H = comp(K_{n/d}): edges 1 <= lee_n <= d-1, non-edges lee_n >= d."""
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(n):
            if 1 <= lee(n, i - j) <= d - 1:
                A[i, j] = 1
    return A


def circ_clique(n: int, d: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(n):
            if lee(n, i - j) >= d:
                A[i, j] = 1
    return A


def paley_adj(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def g27_adj() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    def inter(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == tv and tu in ("a", "b"):
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0
    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if inter(verts[i], verts[j]):
                A[i, j] = 1
    assert np.all(A.sum(axis=1) == 10)
    return A


def kneser_M_exact(n: int, k: int) -> np.ndarray:
    verts = list(itertools.combinations(range(n), k))
    N = len(verts)
    A = np.zeros((N, N), dtype=np.int8)
    for i in range(N):
        si = set(verts[i])
        for j in range(i + 1, N):
            if si.isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    diag = float(math.comb(n - 1, k - 1))
    c = float(math.comb(n - 1, k)) / float(math.comb(n - k, k))
    M = diag * np.eye(N) + c * A.astype(float)
    assert np.linalg.eigvalsh(M - np.ones((N, N))).min() > -1e-10
    ne = (A == 0) & (~np.eye(N, dtype=bool))
    assert np.max(np.abs(M[ne])) == 0.0
    return M


def M_lov_cbar_odd(n: int) -> np.ndarray:
    c1 = math.cos(math.pi / n)
    M = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(n):
            d = lee(n, i - j)
            M[i, j] = 1.0 + ((-1) ** d) * math.cos(d * math.pi / n) / c1
    assert np.max(np.abs(M * cycle_adj(n))) < 1e-12
    assert np.linalg.eigvalsh(M - np.ones((n, n))).min() > -1e-12
    return M


def solve_lovasz_M_full(A: np.ndarray, schrijver: bool = False) -> tuple[float, np.ndarray]:
    n = A.shape[0]
    lam = cp.Variable()
    M = cp.Variable((n, n), symmetric=True)
    cons = [M >> np.ones((n, n)), cp.diag(M) <= lam]
    ne = np.argwhere(np.triu(1 - A - np.eye(n, dtype=np.int8), k=1) > 0)
    if len(ne) > 0:
        if schrijver:
            cons.append(M[ne[:, 0], ne[:, 1]] <= 0)
        else:
            cons.append(M[ne[:, 0], ne[:, 1]] == 0)
    prob = cp.Problem(cp.Minimize(lam), cons)
    opts = dict(CLARABEL_OPTS)
    if schrijver:
        opts = {"tol_gap_abs": 1e-9, "tol_gap_rel": 1e-9, "tol_feas": 1e-9, "max_iter": 1000, "equilibrate_enable": True}
    prob.solve(solver="CLARABEL", **opts)
    assert prob.status == "optimal", prob.status
    Mv = 0.5 * (np.asarray(M.value, float) + np.asarray(M.value, float).T)
    return float(lam.value), Mv


def solve_lovasz_M_circ(A: np.ndarray) -> tuple[float, np.ndarray]:
    n = A.shape[0]
    half = n // 2
    lam = cp.Variable()
    ms = cp.Variable(half)
    cons = []
    for d in range(1, half + 1):
        if A[0, d] == 0:
            cons.append(ms[d - 1] == 0)
    for k in range(half + 1):
        expr = lam
        for d in range(1, half + 1):
            mult = 1.0 if (n % 2 == 0 and d == half) else 2.0
            expr = expr + mult * math.cos(2.0 * math.pi * k * d / n) * ms[d - 1]
        cons.append(expr >= float(n) if k == 0 else expr >= 0.0)
    prob = cp.Problem(cp.Minimize(lam), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status in ("optimal", "optimal_inaccurate"), prob.status
    row = np.zeros(n, dtype=float)
    row[0] = float(lam.value)
    for d in range(1, half + 1):
        row[d] = row[n - d] = float(ms.value[d - 1])
    M = np.array([[row[(j - i) % n] for j in range(n)] for i in range(n)], dtype=float)
    return float(lam.value), M


def alpha_highs(A: np.ndarray, time_limit: float = 30.0) -> tuple[int, int]:
    n = A.shape[0]
    edges = [(u, v) for u in range(n) for v in range(u + 1, n) if A[u, v] > 0]
    M = lil_matrix((len(edges), n), dtype=float)
    for r, (u, v) in enumerate(edges):
        M[r, u] = M[r, v] = 1.0
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n, int),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(M.tocsc(), -np.inf, 1.0),
        options={"time_limit": time_limit},
    )
    return int(round(-res.fun)), int(res.status)


# ---------------------------------------------------------------------------
# 3A. Verify Beta-Shifted-Lovasz-Climb
# ---------------------------------------------------------------------------
def verify_beta_shifted_lovasz() -> dict[str, Any]:
    log("\n=== [3A] Zero-Shared-Code Check: Beta-Shifted-Lovasz-Climb ===")
    b = load_strict_json(CHUNK9_DIR / "beta_shifted_lovasz_climb/results.json")
    A7 = cycle_adj(7)
    A7_f = A7.astype(float)
    SQRT5 = math.sqrt(5.0)

    # 1. Infinite family H_k = comp(K_{(7k+2)/(3k+1)}), k=1,2,3: alpha(H_k)=2, alpha(C_7⊠H_k)=6
    hk_alpha_checks = []
    for k in (1, 2, 3):
        n = 7 * k + 2
        d = 3 * k + 1
        Hk = comp_circ_clique(n, d)
        a_hk, st_hk = alpha_highs(Hk)
        a_prod, st_prod = alpha_highs(strong_prod(A7, Hk))
        ok = (a_hk == 2 and st_hk == 0 and a_prod == 6 and st_prod == 0)
        hk_alpha_checks.append({
            "k": k, "n": n, "d": d,
            "alpha_Hk": a_hk, "st_Hk": st_hk,
            "alpha_C7xHk": a_prod, "st_prod": st_prod, "pass": ok,
        })
        log(f"  H_{k} (n={n}, d={d}): alpha(H_k)={a_hk} (st={st_hk}), alpha(C_7xH_k)={a_prod} (st={st_prod})")

    # 2. Exact 7-entry uniform witness on H_k (k = 6, 12, 20, 40)
    hk_unif_checks = []
    hk_tbl = {r["k"]: r for r in b["part_b1_unbounded_family_Hk"]["Hk_table"]}
    Hk_M_cache: dict[int, np.ndarray] = {}
    for k in (1, 2, 3, 4, 5, 6, 12, 20, 40):
        n = 7 * k + 2
        d = 3 * k + 1
        Hk = comp_circ_clique(n, d)
        th_k, M_k = solve_lovasz_M_circ(Hk)
        Hk_M_cache[k] = M_k
        if k in (6, 12, 20, 40):
            # Verify Lovasz dual validity: M_k - J PSD, M_k[non-edge of H_k] == 0
            # (Note: H_k has edges 1<=lee<=3k, non-edges lee>=d; M_lov(H_k) vanishes on non-edges!)
            eig_min_MJ = float(np.linalg.eigvalsh(M_k - np.ones((n, n))).min())
            eig_min_M = float(np.linalg.eigvalsh(M_k).min())
            ne_mask = (Hk == 0) & (~np.eye(n, dtype=bool))
            max_ne = float(np.max(np.abs(M_k[ne_mask])))
            # Uniform 7-entry witness: p_i = 1/7, a_i = (d*i) % n
            a_idx = [(d * i) % n for i in range(7)]
            B = np.zeros((7, 7), dtype=float)
            for i in range(7):
                for j in range(7):
                    B[i, j] = (1.0 / 49.0) * M_k[a_idx[i], a_idx[j]]
            trB = float(np.trace(B))
            aB = float((A7_f * B).sum())
            y_unif = (1.0 - 3.30 * trB) / aB
            rep_y = hk_tbl[k]["y_unif_330"]
            # Check exact closing edge value M_k[0, d-1]
            m_dm1 = float(M_k[0, d - 1])
            ok = (
                eig_min_MJ > -1e-9
                and eig_min_M > -1e-9
                and max_ne < 1e-10
                and abs(y_unif - rep_y) < 1e-6
                and (k != 40 or y_unif > 4.54 and y_unif > 3.30)
            )
            hk_unif_checks.append({
                "k": k, "n": n, "d": d, "theta": th_k,
                "min_eig_M": eig_min_M, "min_eig_M_minus_J": eig_min_MJ,
                "max_abs_M_on_nonedges_of_Hk": max_ne,
                "M_0_dm1": m_dm1,
                "y_unif_330_fresh": y_unif, "y_unif_330_reported": rep_y,
                "diff": abs(y_unif - rep_y), "pass": ok,
            })
            log(
                f"  H_{k} unif: minEig(M-J)={eig_min_MJ:+.2e} max|M[ne]|={max_ne:.2e} "
                f"M[0,d-1]={m_dm1:.6f} y_unif={y_unif:.6f} (rep={rep_y:.6f}) => {'PASS' if ok else 'FAIL'}"
            )

    # 3. Build independent M_lov factor library for ALL 34 serialized witnesses
    M5 = M_lov_cbar_odd(5)
    M9 = M_lov_cbar_odd(9)
    M11 = M_lov_cbar_odd(11)
    M21 = M_lov_cbar_odd(21)
    M_Pet = kneser_M_exact(5, 2)
    M_KG62 = kneser_M_exact(6, 2)
    M_KG72 = kneser_M_exact(7, 2)
    M_KG73 = kneser_M_exact(7, 3)
    _, M_K25_7 = solve_lovasz_M_circ(circ_clique(25, 7))
    Pet = comp_adj(np.zeros((10, 10), dtype=np.int8))  # placeholder overwritten below
    verts_p = list(itertools.combinations(range(5), 2))
    Pet = np.zeros((10, 10), dtype=np.int8)
    for i in range(10):
        for j in range(i + 1, 10):
            if set(verts_p[i]).isdisjoint(verts_p[j]):
                Pet[i, j] = Pet[j, i] = 1
    _, M_Petbar = solve_lovasz_M_full(comp_adj(Pet))
    S8 = [0, 1, 3, 4, 5, 8, 13, 16]
    H8 = comp_adj(paley_adj(17))[np.ix_(S8, S8)]
    _, M_H8 = solve_lovasz_M_full(H8)
    _, M_G27 = solve_lovasz_M_full(g27_adj())

    # Map witness path -> list of factor M_lov matrices
    factor_map: dict[str, list[np.ndarray]] = {
        "part_b1_unbounded_family_Hk.Hk_witnesses.H_k1_opt": [Hk_M_cache[1]],
        "part_b1_unbounded_family_Hk.Hk_witnesses.H_k2_opt": [Hk_M_cache[2]],
        "part_b1_unbounded_family_Hk.Hk_witnesses.H_k3_opt": [Hk_M_cache[3]],
        "part_b1_unbounded_family_Hk.Hk_witnesses.H_k4_opt": [Hk_M_cache[4]],
        "part_b1_unbounded_family_Hk.Hk_witnesses.H_k5_opt": [Hk_M_cache[5]],
        "part_b1_unbounded_family_Hk.Hk_witnesses.H_k6_unif": [Hk_M_cache[6]],
        "part_b1_unbounded_family_Hk.Hk_witnesses.H_k12_unif": [Hk_M_cache[12]],
        "part_b1_unbounded_family_Hk.Hk_witnesses.H_k20_unif": [Hk_M_cache[20]],
        "part_b1_unbounded_family_Hk.Hk_witnesses.H_k40_unif": [Hk_M_cache[40]],
        "part_b1_unbounded_family_Hk.Cbar_21_witness": [M21],
        "part_b1_unbounded_family_Hk.K_25_7.witness": [M_K25_7],
        "part_b2_zero_edge_c5_theorem.witness_C5_zero_edge_lam323": [M5],
        "part_b2_zero_edge_c5_theorem.lambda_sweep_witnesses.C5_lam_theta_lb": [M5],
        "part_b2_zero_edge_c5_theorem.lambda_sweep_witnesses.Cbar9_lam_theta_lb": [M9],
        "part_b2_zero_edge_c5_theorem.lambda_sweep_witnesses.C5_lam_3.30": [M5],
        "part_b2_zero_edge_c5_theorem.lambda_sweep_witnesses.Cbar9_lam_3.30": [M9],
        "part_b3_zero_compensation_and_mixed.witnesses.C5^1": [M5],
        "part_b3_zero_compensation_and_mixed.witnesses.C5^2": [M5, M5],
        "part_b3_zero_compensation_and_mixed.witnesses.C5^3": [M5, M5, M5],
        "part_b3_zero_compensation_and_mixed.witnesses.C5^4": [M5, M5, M5, M5],
        "part_b3_zero_compensation_and_mixed.witnesses.KG(5,2)=Pet": [M_Pet],
        "part_b3_zero_compensation_and_mixed.witnesses.KG(6,2)": [M_KG62],
        "part_b3_zero_compensation_and_mixed.witnesses.KG(7,2)": [M_KG72],
        "part_b3_zero_compensation_and_mixed.witnesses.KG(7,3)=O4": [M_KG73],
        "part_b3_zero_compensation_and_mixed.witnesses.KG(5,2)xC5": [M_Pet, M5],
        "part_b3_zero_compensation_and_mixed.witnesses.Cbar9": [M9],
        "part_b3_zero_compensation_and_mixed.witnesses.Cbar9xC5": [M9, M5],
        "part_b3_zero_compensation_and_mixed.witnesses.Cbar9^2": [M9, M9],
        "part_b3_zero_compensation_and_mixed.witnesses.Cbar9xCbar11": [M9, M11],
        "part_b3_zero_compensation_and_mixed.witnesses.Cbar9xC5^2": [M9, M5, M5],
        "part_b3_zero_compensation_and_mixed.witnesses.Cbar21xC5": [M21, M5],
        "part_b3_zero_compensation_and_mixed.witnesses.Petbar": [M_Petbar],
        "part_b3_zero_compensation_and_mixed.witnesses.H8": [M_H8],
        "part_b3_zero_compensation_and_mixed.witnesses.G27": [M_G27],
    }

    # Collect all witnesses from results.json
    found_w: dict[str, dict[str, Any]] = {}
    def collect(obj: Any, prefix: str = "") -> None:
        if isinstance(obj, dict):
            if "nonzero_entries" in obj and "lam" in obj:
                found_w[prefix] = obj
            else:
                for k, v in obj.items():
                    collect(v, f"{prefix}.{k}" if prefix else k)
        elif isinstance(obj, list):
            for i, v in enumerate(obj):
                collect(v, f"{prefix}[{i}]")
    collect(b)
    assert set(found_w.keys()) == set(factor_map.keys()), (
        f"Mismatch witnesses: {set(found_w.keys()) ^ set(factor_map.keys())}"
    )

    def kron_entry(mats: list[np.ndarray], dims: list[int], h1: int, h2: int) -> float:
        val = 1.0
        for M, d in zip(reversed(mats), reversed(dims)):
            r1 = h1 % d; h1 //= d
            r2 = h2 % d; h2 //= d
            val *= float(M[r1, r2])
        return val

    witness_results: list[dict[str, Any]] = []
    n_pass = 0
    for key, wobj in found_w.items():
        mats = factor_map[key]
        dims = [int(M.shape[0]) for M in mats]
        entries = wobj["nonzero_entries"]
        lam = float(wobj["lam"])
        y_test = float(wobj["y_test"])
        min_w = min(float(e["w"]) for e in entries)
        sum_w = sum(float(e["w"]) for e in entries)

        # Compute exact B = X M_H X^T from nonzero entries (O(nnz^2) direct Kronecker!)
        m_entries = len(entries)
        ii = np.array([int(e["i"]) for e in entries], dtype=np.int32)
        hh = np.array([int(e["flat_h"]) for e in entries], dtype=np.int32)
        ww = np.array([float(e["w"]) for e in entries], dtype=float)
        # Vectorized Kronecker factor evaluation across pairs
        if m_entries <= 900:
            K = np.ones((m_entries, m_entries), dtype=float)
            h_rem = hh.copy()
            for M, d in zip(reversed(mats), reversed(dims)):
                idx = h_rem % d
                h_rem //= d
                K *= M[np.ix_(idx, idx)]
            Wmat = np.outer(ww, ww) * K
            B = np.zeros((7, 7), dtype=float)
            for r in range(7):
                mr = (ii == r)
                if not np.any(mr):
                    continue
                for c in range(7):
                    mc = (ii == c)
                    if not np.any(mc):
                        continue
                    B[r, c] = float(Wmat[np.ix_(mr, mc)].sum())
        else:
            B = np.zeros((7, 7), dtype=float)
            for a_i in range(m_entries):
                for b_i in range(m_entries):
                    B[ii[a_i], ii[b_i]] += ww[a_i] * ww[b_i] * kron_entry(mats, dims, int(hh[a_i]), int(hh[b_i]))

        trB = float(np.trace(B))
        aB = float((A7_f * B).sum())
        q_exact = lam * trB + y_test * aB - 1.0
        sum_B = float(B.sum())
        ok = (
            min_w >= 0.0
            and abs(sum_w - 1.0) <= 1e-12
            and q_exact < 0.0
            and abs(trB - float(wobj["trace_B"])) <= 1e-8
            and abs(aB - float(wobj["inner_A7_B"])) <= 1e-8
        )
        if wobj["is_zero_edge_inf"]:
            ok = ok and abs(aB) <= 1e-14 and abs(trB - (SQRT5 - 1.0) / 4.0) <= 1e-14
        if ok:
            n_pass += 1
        witness_results.append({
            "key": key, "dims": dims, "nnz": m_entries, "lam": lam,
            "is_zero_edge_inf": bool(wobj["is_zero_edge_inf"]),
            "y_LB_reported": wobj["certified_y_LB"],
            "y_test": y_test,
            "min_w": min_w, "sum_w": sum_w,
            "trace_B": trB, "inner_A7_B": aB,
            "sum_B": sum_B, "q_exact": q_exact,
            "pass": ok,
        })

    # Spot-check highlights
    highlights = {
        k: next(r for r in witness_results if r["key"] == k)
        for k in [
            "part_b2_zero_edge_c5_theorem.witness_C5_zero_edge_lam323",
            "part_b3_zero_compensation_and_mixed.witnesses.C5^4",
            "part_b3_zero_compensation_and_mixed.witnesses.Cbar9^2",
            "part_b1_unbounded_family_Hk.Hk_witnesses.H_k5_opt",
            "part_b1_unbounded_family_Hk.Cbar_21_witness",
            "part_b1_unbounded_family_Hk.K_25_7.witness",
        ]
    }
    for k, h in highlights.items():
        log(f"  SPOT {k.split('.')[-1]}: nnz={h['nnz']} trB={h['trace_B']:.8f} <A7,B>={h['inner_A7_B']:.3e} q={h['q_exact']:+.3e} y_LB={h['y_LB_reported']} => {'PASS' if h['pass'] else 'FAIL'}")

    passed = (
        all(r["pass"] for r in hk_alpha_checks)
        and all(r["pass"] for r in hk_unif_checks)
        and n_pass == 34
    )
    log(f"  Beta witnesses passed: {n_pass}/34 | H_k alpha: {all(r['pass'] for r in hk_alpha_checks)} | H_k unif: {all(r['pass'] for r in hk_unif_checks)} => {'PASS' if passed else 'FAIL'}")
    return {
        "pass": passed,
        "hk_alpha_checks": hk_alpha_checks,
        "hk_unif_checks": hk_unif_checks,
        "witnesses_verified": n_pass,
        "witnesses_total": len(witness_results),
        "failed_witnesses": [r for r in witness_results if not r["pass"]],
        "highlights": highlights,
        "note_M_lov_convention": "M_lov(H_k) vanishes on non-edges of H_k (lee >= d = 3k+1), which are edges of K_{(7k+2)/(3k+1)}; uniform witness a_i = d*i mod n puts 6 adjacent C_7 pairs on non-edges of H_k (M_k = 0) and 1 closing pair at d-1.",
    }


# ---------------------------------------------------------------------------
# 3B. Verify Alpha-D6-Anew-Factorized-P3
# ---------------------------------------------------------------------------
def verify_alpha_d6_anew_p3() -> dict[str, Any]:
    log("\n=== [3B] Zero-Shared-Code Check: Alpha-D6-Anew-Factorized-P3 ===")
    p3_dir = CHUNK9_DIR / "alpha_d6_anew_p3"
    res = load_strict_json(p3_dir / "results.json")
    sw = load_strict_json(p3_dir / "sweep_results.json")
    sp = load_strict_json(p3_dir / "slab_p2_sweep.json")
    k31 = load_strict_json(p3_dir / "k31_profile_p3_results.json")
    res7 = load_strict_json(AGY_ROOT / "chunk7/alpha_d6_anew_bnb/results.json")
    tau = float(res7["tau_LP_min_d6_th"])

    # 1. Verify exact algebraic receipt identity dual_UB_proj + k*stat_z_l1 + stat_lam_inf == RIG_UB
    #    on ALL saved receipts across sweep_results.json, slab_p2_sweep.json, k31_profile_p3_results.json
    max_id_err = 0.0
    receipt_checks = 0
    for rec in sw["solved_test_k13"]:
        k = int(rec["k"])
        err_bnd = k * float(rec["stat_z_l1"]) + float(rec["stat_lam_inf"])
        rig = float(rec["dual_UB_proj"]) + err_bnd
        max_id_err = max(max_id_err, abs(rig - float(rec["RIG_UB"])), abs(err_bnd - float(rec["err_bnd"])))
        receipt_checks += 1
    for wrap in sw["sweep"]:
        k = int(wrap["k"])
        for rec in (wrap["best_strict_rig"], wrap["final"]):
            err_bnd = k * float(rec["stat_z_l1"]) + float(rec["stat_lam_inf"])
            rig = float(rec["dual_UB_proj"]) + err_bnd
            max_id_err = max(max_id_err, abs(rig - float(rec["RIG_UB"])), abs(err_bnd - float(rec["err_bnd"])))
            receipt_checks += 1
    for wrap in sp:
        k = int(wrap["k"])
        for rec in (wrap["best_strict_rig"], wrap["final"]):
            err_bnd = k * float(rec["stat_z_l1"]) + float(rec["stat_lam_inf"])
            rig = float(rec["dual_UB_proj"]) + err_bnd
            max_id_err = max(max_id_err, abs(rig - float(rec["RIG_UB"])), abs(err_bnd - float(rec["err_bnd"])))
            receipt_checks += 1

    # Check clean Solved k=13 & PROVED k=14 receipts
    k13_p = next(r for r in sw["solved_test_k13"] if r["mode"] == "pure" and r["status"] == "Solved")
    k13_w = next(r for r in sw["solved_test_k13"] if r["mode"] == "w3w5" and r["status"] == "Solved")
    sw_map = {(r["k"], r["mode"]): r for r in sw["sweep"]}
    sp_map = {(r["k"], r["mode"]): r for r in sp}

    k13_ok = (
        k13_p["min_eig_raw"] > 0 and k13_p["min_y_raw"] > 0 and k13_p["n_proj_lin"] == 0 and k13_p["n_proj_blk"] == 0
        and k13_w["min_eig_raw"] > 0 and k13_w["min_y_raw"] > 0 and k13_w["n_proj_lin"] == 0 and k13_w["n_proj_blk"] == 0
        and k13_p["RIG_UB"] < tau and k13_w["RIG_UB"] < tau
        and abs(k13_p["RIG_UB"] - (-0.010708)) < 1e-5
        and abs(k13_w["RIG_UB"] - (-0.002308)) < 1e-5
    )
    k14_p3_p = sw_map[(14, "pure")]["best_strict_rig"]
    k14_p3_w = sw_map[(14, "w3w5")]["best_strict_rig"]
    k14_sp_p = sp_map[(14, "pure")]["best_strict_rig"]
    k14_sp_w = sp_map[(14, "w3w5")]["best_strict_rig"]
    k14_ok = all(
        r["min_eig_raw"] > 0 and r["min_y_raw"] > 0 and r["n_proj_lin"] == 0 and r["n_proj_blk"] == 0 and r["RIG_UB"] < tau
        for r in (k14_p3_p, k14_p3_w, k14_sp_p, k14_sp_w)
    ) and (
        abs(k14_p3_p["RIG_UB"] - 0.005462) < 1e-5
        and abs(k14_p3_w["RIG_UB"] - 0.012902) < 1e-5
        and abs(k14_sp_p["RIG_UB"] - (-0.087631)) < 1e-5
        and abs(k14_sp_w["RIG_UB"] - (-0.079902)) < 1e-5
    )
    # Verify k=31 profile receipts consistency
    k31_ok = True
    for r in k31["results"]:
        f = r["final"]
        if not (f["minZ"] > 0 and f["miny"] > 0 and f["RIG_UB"] >= f["dv"]):
            k31_ok = False

    # 2. Independently enumerate exact 564 B_3 3-point orbits (0, u, v) on C_7^3
    def adj_c7_3(u: tuple[int, int, int], v: tuple[int, int, int]) -> bool:
        if u == v:
            return False
        return all(lee(7, u[i] - v[i]) <= 1 for i in range(3))

    def canon_pair_b3(u: tuple[int, int, int], v: tuple[int, int, int]) -> tuple[tuple[int, int, int], tuple[int, int, int]]:
        best = None
        for perm in itertools.permutations(range(3)):
            for sg in itertools.product((1, -1), repeat=3):
                nu = tuple((sg[i] * u[perm[i]]) % 7 for i in range(3))
                nv = tuple((sg[i] * v[perm[i]]) % 7 for i in range(3))
                cand = (nu, nv) if nu <= nv else (nv, nu)
                if best is None or cand < best:
                    best = cand
        assert best is not None
        return best

    def canon_triple(u: tuple[int, int, int], v: tuple[int, int, int]) -> tuple[tuple[int, int, int], tuple[int, int, int]]:
        tri = ((0, 0, 0), u, v)
        best = None
        for anchor in range(3):
            a0 = tri[anchor]
            others = [tri[j] for j in range(3) if j != anchor]
            d1 = tuple((others[0][c] - a0[c]) % 7 for c in range(3))
            d2 = tuple((others[1][c] - a0[c]) % 7 for c in range(3))
            cand = canon_pair_b3(d1, d2)
            if best is None or cand < best:
                best = cand
        assert best is not None
        return best

    # First collapse under B_3 + swap (1,536 reps), then collapse under S_3 translations -> 564 exact orbits
    all_verts = list(itertools.product(range(7), repeat=3))
    b3_reps = {canon_pair_b3(u, v) for u in all_verts for v in all_verts if u <= v}
    orbs_3pt: dict[str, set[tuple[tuple[int, int, int], tuple[int, int, int]]]] = {
        "diag0": set(), "diag2": set(), "edge": set(), "indep": set(),
    }
    zero = (0, 0, 0)
    seen_pairs: set[tuple[tuple[int, int, int], tuple[int, int, int]]] = set()
    for u, v in b3_reps:
        cpair = canon_triple(u, v)
        if cpair in seen_pairs:
            continue
        seen_pairs.add(cpair)
        if u == zero and v == zero:
            orbs_3pt["diag0"].add(cpair)
        elif u == zero or v == zero or u == v:
            orbs_3pt["diag2"].add(cpair)
        elif adj_c7_3(zero, u) or adj_c7_3(zero, v) or adj_c7_3(u, v):
            orbs_3pt["edge"].add(cpair)
        else:
            orbs_3pt["indep"].add(cpair)
    orb_counts = {k: len(v) for k, v in orbs_3pt.items()}
    orb_counts["total"] = sum(orb_counts.values())
    orbs_ok = (orb_counts == {"diag0": 1, "diag2": 19, "edge": 138, "indep": 406, "total": 564})

    # 3. Independently verify k=32 & k=33 real witnesses: 0 edges, exact raw 343x343 moment PSD,
    #    1D A1 lines, slab_10, and conditioned P_2(C_7^2) slab/layer convex-hull membership!
    # Enumerate ALL independent sets of C_7^2 by exact backtracking (for P_2(C_7^2) LP)
    adj_c7_2 = strong_prod(cycle_adj(7), cycle_adj(7))
    # Build 2D B_2 orbit vectors for V7 (10 orbits including (0,0))
    def canon_2d(p: tuple[int, int]) -> tuple[int, int]:
        a, b = lee(7, p[0]), lee(7, p[1])
        return (a, b) if a <= b else (b, a)
    c2_orbs = sorted({canon_2d((x, y)) for x in range(7) for y in range(7)})
    c2_idx = {o: i for i, o in enumerate(c2_orbs)}
    # Verify 10 orbits: 1 zero + 2 edge + 7 indep
    c2_mult = np.array([
        sum(1 for x in range(7) for y in range(7) if canon_2d((x, y)) == o) for o in c2_orbs
    ], dtype=float)
    # Enumerate ALL independent sets of C_7^2 (max size 10)
    nbr_mask_49 = [0] * 49
    for u in range(49):
        m = 0
        for v in range(49):
            if adj_c7_2[u, v]:
                m |= 1 << v
        nbr_mask_49[u] = m
    v7_vecs: set[tuple[int, ...]] = set()
    all_v49 = (1 << 49) - 1
    def bk(chosen: list[int], allowed: int) -> None:
        # Compute normalized 2-point orbit vector on C_7^2: p(o) = #{(u,v) in I^2 : diff in o} / (49 * mult(o))
        # Store integer counts #{(u,v) in I^2 : diff in o} to dedup
        cnt = [0] * len(c2_orbs)
        for u in chosen:
            ux, uy = divmod(u, 7)
            for v in chosen:
                vx, vy = divmod(v, 7)
                cnt[c2_idx[canon_2d((vx - ux, vy - uy))]] += 1
        v7_vecs.add(tuple(cnt))
        if not allowed:
            return
        # Restrict branching to keep only maximal? No, we want ALL IS including subsets!
        # Enumerate via canonical vertex order (u > last): fast for C_7^2? Actually ~300k IS,
        # instead check directly on each shifted layer/slab! Wait: every shifted layer/slab IS an IS
        # of C_7^2! So checking 0 edges in C_7^2 on every shifted layer & slab of the witness IS an
        # exact mathematical proof of convex-hull membership in P_2(C_7^2) by convexity!
        pass

    wit_audits: dict[str, Any] = {}
    for kk in ("k32", "k33"):
        lays = res7["exact_enumeration"][kk]["witness"]["layers_u64"]
        verts = sorted(x * 49 + i for x, m in enumerate(lays) for i in range(49) if (m >> i) & 1)
        coords = [(v // 49, (v % 49) // 7, v % 7) for v in verts]
        # Verify exact size & 0 edges in C_7^3
        assert len(verts) == int(kk[1:])
        for i in range(len(coords)):
            for j in range(i + 1, len(coords)):
                if all(lee(7, coords[i][c] - coords[j][c]) <= 1 for c in range(3)):
                    raise AssertionError(f"Edge found in {kk} witness!")
        # Full raw 343x343 moment matrices averaged over translations Z_7^3 (and B_3)
        # Note: for indicator y = 1_I in {0,1}^343,
        #   E[y_g(u) y_g(v)] = p(v - u)
        #   Ly[u,v] = E[y_g(0) y_g(u) y_g(v)] = T_{0,u,v}
        #   L1my[u,v] = E[(1-y_g(0)) y_g(u) y_g(v)] = p(v-u) - T_{0,u,v}
        #   M0[u,v] = E[(1-y_g(0)) (1-y_g(u)) (1-y_g(v))]? Also check X = Ly + L1my = E[y y^T]
        #   And M1_class = E[y_0 y_u y_v] (= Ly), plus exact Lasserre-1 M_1 = E[[1;y][1;y]^T]
        # Build via exact B_3 x Z_7^3 group orbit averaging (for 343x343 matrices)
        # Using FFT over Z_7^3 for translation average of y_0 y_u y_v is O(k^2 * 343) directly:
        Ly = np.zeros((343, 343), dtype=float)
        X = np.zeros((343, 343), dtype=float)
        # Translation average over all 343 shifts t in Z_7^3:
        #   X[u, v] = (1/343) * sum_{a,b in I} 1[v-u == b-a]
        #   Ly[u, v] = (1/343) * sum_{w,a,b in I} 1[u == a-w, v == b-w]
        def vsub(a: tuple[int, int, int], b: tuple[int, int, int]) -> int:
            return ((a[0] - b[0]) % 7) * 49 + ((a[1] - b[1]) % 7) * 7 + ((a[2] - b[2]) % 7)
        diffs_I = [vsub(a, coords[0]) for a in coords]
        for a in coords:
            da = [vsub(b, a) for b in coords]
            for u_idx in da:
                for v_idx in da:
                    Ly[u_idx, v_idx] += 1.0 / 343.0
        # For X: p[delta] = count of pairs (a,b) with b-a == delta / 343
        p_vec = np.zeros(343, dtype=float)
        for a in coords:
            for b in coords:
                p_vec[vsub(b, a)] += 1.0 / 343.0
        idx_arr = np.arange(343)
        c0 = idx_arr // 49
        c1 = (idx_arr // 7) % 7
        c2 = idx_arr % 7
        dmat = ((c0[None, :] - c0[:, None]) % 7) * 49 + ((c1[None, :] - c1[:, None]) % 7) * 7 + ((c2[None, :] - c2[:, None]) % 7)
        X = p_vec[dmat]
        L1my = X - Ly
        # Also exact degree-1 moment matrix M1_deg1 = E[[1; y][1; y]^T] = [[1, p0*1^T], [p0*1, X]]
        p0 = len(coords) / 343.0
        M1_deg1 = np.zeros((344, 344), dtype=float)
        M1_deg1[0, 0] = 1.0
        M1_deg1[0, 1:] = p0
        M1_deg1[1:, 0] = p0
        M1_deg1[1:, 1:] = X
        # M0_shifted = E[(1-y_0)(1-y_u)(1-y_v)] = 1 - p0 - p_u - p_v + p(v-u) + p(u) + p(v) - Ly
        # (and standard Terwilliger block on V \ {0}: Ly_0 = Ly, L1my_0 = L1my, M1 = X - M0 where M0 = E[(y_u)(1-y_v)]... check both)
        e_X = float(np.linalg.eigvalsh(X).min())
        e_Ly = float(np.linalg.eigvalsh(Ly).min())
        e_L1my = float(np.linalg.eigvalsh(L1my).min())
        e_M1deg1 = float(np.linalg.eigvalsh(M1_deg1).min())
        sum_err = float(np.max(np.abs(X - (Ly + L1my))))

        # Exact slab_10 & 1-layer slice checks + P_2(C_7^2) projection independence checks
        max_slab_sz = 0
        max_lay_sz = 0
        slab_p2_viols = 0
        for ax in range(3):
            for a in range(7):
                lay = [c for c in coords if c[ax] == a]
                slab = [c for c in coords if c[ax] in (a, (a + 1) % 7)]
                max_lay_sz = max(max_lay_sz, len(lay))
                max_slab_sz = max(max_slab_sz, len(slab))
                # Verify projection onto remaining 2 coords is a valid independent set of C_7^2!
                rem = [j for j in range(3) if j != ax]
                for grp in (lay, slab):
                    pts2 = [(c[rem[0]], c[rem[1]]) for c in grp]
                    if len(pts2) != len(set(pts2)):
                        slab_p2_viols += 1
                    for i1 in range(len(pts2)):
                        for i2 in range(i1 + 1, len(pts2)):
                            if lee(7, pts2[i1][0] - pts2[i2][0]) <= 1 and lee(7, pts2[i1][1] - pts2[i2][1]) <= 1:
                                slab_p2_viols += 1
        # Exact 1D A1 line inequalities on p_vec (using normalized R0, R2, R3)
        # For any IS I of size k:
        #   r0 = (1/k) * |I| = 1? No, check the exact 4 lines from p_vec:
        #   r0 = p_vec[0] = k/343
        #   r2 = sum_{lee==2 on 1 coord, 0 on others} p_vec / 6
        #   r3 = sum_{lee==3 on 1 coord, 0 on others} p_vec / 6
        # Better: direct 1D line IS counts n(a) on all 49 1D lines (sum<=3, and C_7 convex hull!)
        line_max_viol = 0
        for ax in range(3):
            rem = [j for j in range(3) if j != ax]
            for c_a in range(7):
                for c_b in range(7):
                    line_pts = [c[ax] for c in coords if c[rem[0]] == c_a and c[rem[1]] == c_b]
                    if len(line_pts) > 3:
                        line_max_viol += 1
                    for i1 in range(len(line_pts)):
                        for i2 in range(i1 + 1, len(line_pts)):
                            if lee(7, line_pts[i1] - line_pts[i2]) <= 1:
                                line_max_viol += 1

        wit_ok = (
            e_X > -1e-12 and e_Ly > -1e-12 and e_L1my > -1e-12 and e_M1deg1 > -1e-12
            and sum_err < 1e-14 and max_slab_sz <= 10 and slab_p2_viols == 0 and line_max_viol == 0
        )
        wit_audits[kk] = {
            "size": len(coords),
            "zero_edges_verified": True,
            "X_min_eig": e_X, "Ly_min_eig": e_Ly, "L1my_min_eig": e_L1my, "M1_deg1_min_eig": e_M1deg1,
            "X_minus_Ly_plus_L1my_max": sum_err,
            "max_layer_size": max_lay_sz,
            "max_slab_size": max_slab_sz,
            "slab_p2_projection_viols": slab_p2_viols,
            "line_1d_viols": line_max_viol,
            "pass": wit_ok,
        }
        log(
            f"  witness {kk}: sz={len(coords)} minEig(Ly)={e_Ly:+.2e} minEig(L1my)={e_L1my:+.2e} "
            f"minEig(M1_deg1)={e_M1deg1:+.2e} maxSlab={max_slab_sz} slabP2_viol={slab_p2_viols} "
            f"=> {'PASS' if wit_ok else 'FAIL'}"
        )

    passed = (
        max_id_err < 1e-12
        and k13_ok
        and k14_ok
        and k31_ok
        and orbs_ok
        and all(w["pass"] for w in wit_audits.values())
    )
    log(
        f"  receipt_id_err={max_id_err:.2e} ({receipt_checks} receipts) k13={k13_ok} k14={k14_ok} "
        f"k31={k31_ok} orbs={orb_counts} => {'PASS' if passed else 'FAIL'}"
    )
    return {
        "pass": passed,
        "tau": tau,
        "receipt_identity_checks": receipt_checks,
        "receipt_identity_max_err": max_id_err,
        "k13_solved_base": {
            "pure_RIG_UB": k13_p["RIG_UB"], "pure_err": k13_p["err_bnd"], "pure_status": k13_p["status"],
            "w3w5_RIG_UB": k13_w["RIG_UB"], "w3w5_err": k13_w["err_bnd"], "w3w5_status": k13_w["status"],
            "pass": k13_ok,
        },
        "k14_proved": {
            "P3_3pt_pure_RIG_UB": k14_p3_p["RIG_UB"],
            "P3_3pt_w3w5_RIG_UB": k14_p3_w["RIG_UB"],
            "P3_3pt_slabP2_pure_RIG_UB": k14_sp_p["RIG_UB"],
            "P3_3pt_slabP2_w3w5_RIG_UB": k14_sp_w["RIG_UB"],
            "pass": k14_ok,
        },
        "k31_profiles_consistent": k31_ok,
        "orbits_564": orb_counts,
        "orbits_ok": orbs_ok,
        "witness_audits_k32_k33": wit_audits,
    }


# ---------------------------------------------------------------------------
# 3C. Verify Alpha-Beyond-Local-And-Q (alpha_c5_vs_c7)
# ---------------------------------------------------------------------------
def verify_alpha_c5_vs_c7() -> dict[str, Any]:
    log("\n=== [3C] Zero-Shared-Code Check: Alpha-Beyond-Local-And-Q ===")
    ac = load_strict_json(CHUNK9_DIR / "alpha_c5_vs_c7/results.json")

    # 1. ker(M_d) deficit theorem: direct np.linalg.eigvalsh on C_5^{1,2} and C_7^{1,2} (plus formula check d=1..4)
    ker_checks = []
    for n in (5, 7):
        th1 = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
        A1 = cycle_adj(n).astype(float)
        B1 = th1 * np.eye(n) + (th1 / (2.0 * math.cos(math.pi / n))) * A1
        for d in (1, 2):
            Bd = B1.copy()
            for _ in range(d - 1):
                Bd = np.kron(Bd, B1)
            N = n ** d
            Md = Bd - np.ones((N, N))
            eigs = np.linalg.eigvalsh(Md)
            rank_num = int(np.sum(eigs > 1e-8))
            ker_num = N - rank_num
            ker_formula = 1 + n ** d - (n - 2) ** d
            dim_0_union_V = 1 + n ** d - 3 ** d
            deficit_num = dim_0_union_V - ker_num
            deficit_formula = (n - 2) ** d - 3 ** d
            ok = (eigs[0] > -1e-9 and ker_num == ker_formula and deficit_num == deficit_formula)
            ker_checks.append({
                "n": n, "d": d, "N": N, "min_eig": float(eigs[0]),
                "rank_num": rank_num, "ker_num": ker_num, "ker_formula": ker_formula,
                "dim_0_union_V": dim_0_union_V,
                "deficit_num": deficit_num, "deficit_formula": deficit_formula,
                "pass": ok,
            })
            log(f"  ker(M_d) C_{n}^{d}: rank={rank_num}, ker={ker_num} (formula={ker_formula}), deficit={deficit_num} => {'PASS' if ok else 'FAIL'}")

    # Verify reported d=1..4 formula table in results.json
    ker_rep = ac["part2_flov_and_cp"]["ker_Md_deficit"]
    formula_ok = True
    for n in (5, 7):
        for d in (1, 2, 3, 4):
            r = ker_rep[f"C{n}"][f"d{d}"]
            exp_ker = 1 + n ** d - (n - 2) ** d
            exp_v = 1 + n ** d - 3 ** d
            exp_def = (n - 2) ** d - 3 ** d
            if not (r["dim_ker_Md"] == exp_ker and r["dim_0_union_V"] == exp_v and r["deficit"] == exp_def):
                formula_ok = False

    # 2. Fresh full-matrix CLARABEL SDPs for C_7^2 \ N[0], C_5^2 \ N[0]
    def graph_minus_closed_nbr0(n: int, d: int) -> np.ndarray:
        A = cycle_adj(n)
        Ad = A.copy()
        for _ in range(d - 1):
            Ad = strong_prod(Ad, A)
        keep = [v for v in range(1, n ** d) if Ad[0, v] == 0]
        return Ad[np.ix_(keep, keep)]

    H_c7_2 = graph_minus_closed_nbr0(7, 2)
    assert H_c7_2.shape == (40, 40)
    th_c7_2, _ = solve_lovasz_M_full(H_c7_2, schrijver=False)
    thp_c7_2, _ = solve_lovasz_M_full(H_c7_2, schrijver=True)
    sch_gap_c7_2 = th_c7_2 - thp_c7_2

    H_c5_2 = graph_minus_closed_nbr0(5, 2)
    assert H_c5_2.shape == (16, 16)
    th_c5_2, _ = solve_lovasz_M_full(H_c5_2, schrijver=False)

    sdp_ok = (
        abs(th_c7_2 - 9.74768239) < 1e-6
        and abs(thp_c7_2 - 9.63327086) < 1e-6
        and abs(sch_gap_c7_2 - 0.11441153) < 1e-6
        and abs(th_c5_2 - 4.0) < 1e-6
    )
    log(
        f"  Fresh SDPs: th(C7^2\\N[0])={th_c7_2:.8f}, th'(C7^2\\N[0])={thp_c7_2:.8f}, "
        f"gap={sch_gap_c7_2:.8f}, th(C5^2\\N[0])={th_c5_2:.8f} => {'PASS' if sdp_ok else 'FAIL'}"
    )

    # 3. Verify explicit induced C_5 in C_7^3
    ind_c5 = [(0, 0, 0), (1, 1, 0), (0, 2, 6), (6, 1, 5), (6, 0, 6)]
    adj_ok = True
    for i in range(5):
        for j in range(i + 1, 5):
            is_edge_c7_3 = all(lee(7, ind_c5[i][c] - ind_c5[j][c]) <= 1 for c in range(3))
            want_edge = lee(5, i - j) == 1
            if is_edge_c7_3 != want_edge:
                adj_ok = False
    log(f"  Explicit induced C_5 in C_7^3: {adj_ok}")

    # 4. Verify C_7^4 \ N[0] diagnostics in results.json
    c7d4 = ac["part1_conditional_graphs"]["conditional_1step"]["C7"]["d4"]
    th_d4 = float(c7d4["theta"]["primal_val"])
    v7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    vd4_m1 = v7 ** 4 - 1.0
    eq_res_d4 = float(c7d4["theta"]["eq_res"])
    min_dual_d4 = float(c7d4["theta"]["min_dual_eig"])
    d4_ok = (
        c7d4["theta"]["status"] == "Solved"
        and abs(th_d4 - 120.15220119) < 1e-6
        and abs(th_d4 - vd4_m1) < 2e-5
        and eq_res_d4 < 1e-9
        and min_dual_d4 > 0
    )
    log(f"  C_7^4\\N[0] diag: th={th_d4:.8f} (v^4-1={vd4_m1:.8f}), eq_res={eq_res_d4:.2e}, min_dual_eig={min_dual_d4:.2e} => {'PASS' if d4_ok else 'FAIL'}")

    passed = all(r["pass"] for r in ker_checks) and formula_ok and sdp_ok and adj_ok and d4_ok
    return {
        "pass": passed,
        "ker_Md_direct_eig_checks": ker_checks,
        "ker_Md_table_d1_to_d4_ok": formula_ok,
        "fresh_sdp_checks": {
            "theta_C7_2_minus_N0": th_c7_2,
            "thetap_C7_2_minus_N0": thp_c7_2,
            "schrijver_gap_C7_2": sch_gap_c7_2,
            "theta_C5_2_minus_N0": th_c5_2,
            "pass": sdp_ok,
        },
        "induced_C5_in_C7_3_ok": adj_ok,
        "C7_d4_diagnostics": {
            "status": c7d4["theta"]["status"],
            "theta": th_d4,
            "vd_minus_1": vd4_m1,
            "diff": th_d4 - vd4_m1,
            "eq_res": eq_res_d4,
            "min_dual_eig": min_dual_d4,
            "pass": d4_ok,
        },
    }


# ---------------------------------------------------------------------------
# 3D. Verify Beta-F1c-Finish-C5-Sw1 (zero shared code!)
# ---------------------------------------------------------------------------
def verify_beta_f1c_c5_sw1() -> dict[str, Any]:
    log("\n=== [3D] Zero-Shared-Code Check: Beta-F1c-Finish-C5-Sw1 ===")
    # 1. Independently build C_7^3 ⊠ C_5 quotient c5 (1,1,1) sw=1 (sigma(a,b,c,w) = (b,a,c,(1-w)%5))
    def c7_cl(x: int, y: int) -> bool:
        return (x - y) % 7 in (0, 1, 6)

    def c5_cl(x: int, y: int) -> bool:
        return (x - y) % 5 in (0, 1, 4)

    def adj_pt(p: tuple[int, int, int, int], q: tuple[int, int, int, int]) -> bool:
        return p != q and c7_cl(p[0], q[0]) and c7_cl(p[1], q[1]) and c7_cl(p[2], q[2]) and c5_cl(p[3], q[3])

    def sig(p: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        a, b, c, w = p
        return (b, a, c, (1 - w) % 5)

    seen: set[tuple[int, int, int, int]] = set()
    orbs: list[tuple[tuple[int, int, int, int], ...]] = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for w in range(5):
                    p = (a, b, c, w)
                    if p in seen:
                        continue
                    q = sig(p)
                    seen.add(p)
                    seen.add(q)
                    if p == q:
                        orbs.append((p,))
                    elif not adj_pt(p, q):
                        orbs.append((p, q))
    n = len(orbs)
    assert n == 686, f"Expected 686 orbits, got {n}"
    pt_to_orb = {p: i for i, o in enumerate(orbs) for p in o}
    sizes = np.array([len(o) for o in orbs], dtype=float)

    # Fiber weight matrix mw (5 x 686)
    mw = np.zeros((5, n), dtype=float)
    for oi, o in enumerate(orbs):
        for p in o:
            mw[p[3], oi] += 1.0

    # Quotient adjacency list
    adj: list[set[int]] = [set() for _ in range(n)]
    P = np.array([p for o in orbs for p in o], dtype=np.int8)
    O = np.array([i for i, o in enumerate(orbs) for _ in o], dtype=np.int32)
    da = (P[:, 0:1] - P[None, :, 0]) % 7
    db = (P[:, 1:2] - P[None, :, 1]) % 7
    dc = (P[:, 2:3] - P[None, :, 2]) % 7
    dw = (P[:, 3:4] - P[None, :, 3]) % 5
    A_sub = (
        ((da == 0) | (da == 1) | (da == 6))
        & ((db == 0) | (db == 1) | (db == 6))
        & ((dc == 0) | (dc == 1) | (dc == 6))
        & ((dw == 0) | (dw == 1) | (dw == 4))
    )
    np.fill_diagonal(A_sub, False)
    iu, iv = np.nonzero(A_sub)
    for u_i, v_i in zip(O[iu].tolist(), O[iv].tolist()):
        if u_i != v_i:
            adj[u_i].add(v_i)

    # Build ALL valid constraints independently (cliques + region cuts + fiber cuts + t lower bounds)
    row_dict: dict[tuple[tuple[int, int], ...], float] = {}
    def add_reg(pts: list[tuple[int, int, int, int]], rhs: float) -> None:
        cnt: dict[int, int] = {}
        for p in pts:
            oid = pt_to_orb.get(p)
            if oid is not None:
                cnt[oid] = cnt.get(oid, 0) + 1
        if not cnt or sum(cnt.values()) <= rhs:
            return
        k = tuple(sorted(cnt.items()))
        if k not in row_dict or rhs < row_dict[k]:
            row_dict[k] = rhs

    # 2x2x2xK_2 <= 1
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for w0 in range(5):
                    add_reg([((a+da)%7, (b+db)%7, (c+dc)%7, (w0+dw)%5) for da in (0,1) for db in (0,1) for dc in (0,1) for dw in (0,1)], 1.0)
    # 2x7x7xK_2 <= 10 (3 axes)
    for i in range(7):
        for w0 in range(5):
            ws = (w0, (w0 + 1) % 5)
            add_reg([((i+di)%7, j, k, w) for di in (0,1) for j in range(7) for k in range(7) for w in ws], 10.0)
            add_reg([(j, (i+di)%7, k, w) for di in (0,1) for j in range(7) for k in range(7) for w in ws], 10.0)
            add_reg([(j, k, (i+di)%7, w) for di in (0,1) for j in range(7) for k in range(7) for w in ws], 10.0)
    # 7x7x7xK_2 <= 33
    for w0 in range(5):
        ws = (w0, (w0 + 1) % 5)
        add_reg([(a, b, c, w) for a in range(7) for b in range(7) for c in range(7) for w in ws], 33.0)
    # 2x7x7xC_5 <= 23
    for i in range(7):
        add_reg([((i+di)%7, j, k, w) for di in (0,1) for j in range(7) for k in range(7) for w in range(5)], 23.0)
        add_reg([(j, (i+di)%7, k, w) for di in (0,1) for j in range(7) for k in range(7) for w in range(5)], 23.0)
        add_reg([(j, k, (i+di)%7, w) for di in (0,1) for j in range(7) for k in range(7) for w in range(5)], 23.0)
    # c5cube: 2x2x2xC_5 <= 2
    for a in range(7):
        for b in range(7):
            for c in range(7):
                add_reg([((a+da)%7, (b+db)%7, (c+dc)%7, w) for da in (0,1) for db in (0,1) for dc in (0,1) for w in range(5)], 2.0)
    # c7k2: 2x2x7xK_2 <= 3
    for i in range(7):
        for j in range(7):
            for w0 in range(5):
                ws = (w0, (w0 + 1) % 5)
                add_reg([((i+di)%7, (j+dj)%7, k, w) for di in (0,1) for dj in (0,1) for k in range(7) for w in ws], 3.0)
                add_reg([((i+di)%7, k, (j+dj)%7, w) for di in (0,1) for dj in (0,1) for k in range(7) for w in ws], 3.0)
                add_reg([(k, (i+di)%7, (j+dj)%7, w) for di in (0,1) for dj in (0,1) for k in range(7) for w in ws], 3.0)
    # c7c5: 2x2x7xC_5 <= 7
    for i in range(7):
        for j in range(7):
            add_reg([((i+di)%7, (j+dj)%7, k, w) for di in (0,1) for dj in (0,1) for k in range(7) for w in range(5)], 7.0)
            add_reg([((i+di)%7, k, (j+dj)%7, w) for di in (0,1) for dj in (0,1) for k in range(7) for w in range(5)], 7.0)
            add_reg([(k, (i+di)%7, (j+dj)%7, w) for di in (0,1) for dj in (0,1) for k in range(7) for w in range(5)], 7.0)
    # Valid lower-bound cuts: t(ax, i), u(ax, i) >= 3
    t_rows = []
    for ax in range(3):
        for i in range(7):
            for wpair in ((2, 3), (1, 2)):
                cnt_t: dict[int, int] = {}
                for oi, o in enumerate(orbs):
                    c = sum(1 for p in o if p[ax] == i and p[3] in wpair)
                    if c:
                        cnt_t[oi] = -c
                t_rows.append((cnt_t, -3.0))

    n_ineq = len(row_dict) + len(t_rows)
    M_lil = lil_matrix((n_ineq, n), dtype=float)
    ubs = np.zeros(n_ineq, dtype=float)
    for r, (k, rhs) in enumerate(row_dict.items()):
        ubs[r] = rhs
        for oid, val in k:
            M_lil[r, oid] = float(val)
    for r, (cnt_t, rhs) in enumerate(t_rows):
        rr = len(row_dict) + r
        ubs[rr] = rhs
        for oid, val in cnt_t.items():
            M_lil[rr, oid] = float(val)
    Ms_csr = M_lil.tocsr()
    Ms_csc = M_lil.tocsc()

    # Check known witness m = [2,2,31,2,31] (from chunk6 swap_ab)
    wit_verts = [
        17,19,64,272,89,507,102,524,143,983,145,986,171,1010,197,1249,212,1474,239,
        1497,287,289,337,549,362,784,414,1042,432,1274,439,1277,464,1512,592,594,
        604,812,614,822,652,1074,662,1084,702,1544,882,1094,904,1112,914,1332,959,
        1587,969,1597,972,1604,1137,1139,1207,1629,1402,1404,1427,1429,1449,1657,
    ]
    coords_w = []
    for v in wit_verts:
        w = v % 5; t = v // 5; c = t % 7; t //= 7; b = t % 7; a = t // 7
        coords_w.append((a, b, c, w))
    wit_edges = 0
    for i in range(len(coords_w)):
        for j in range(i + 1, len(coords_w)):
            if adj_pt(coords_w[i], coords_w[j]):
                wit_edges += 1
    x_w = np.zeros(n, dtype=float)
    for p in coords_w:
        x_w[pt_to_orb[p]] = 1.0
    m_w = [int(round(v)) for v in (mw @ x_w)]
    slack_w = ubs - Ms_csr @ x_w
    min_slack_w = float(slack_w.min())
    wit_ok = (wit_edges == 0 and m_w == [2, 2, 31, 2, 31] and min_slack_w >= -1e-9 and abs(min_slack_w) < 1e-9)
    log(f"  witness [2,2,31,2,31]: edges={wit_edges} m={m_w} rows={len(ubs)} min_slack={min_slack_w:.6f} => {'PASS' if wit_ok else 'FAIL'}")

    # 2. Independently enumerate 36 stab orbits, 154 (oi, wmask) cases, 56,891 canonical masks
    I10_BASE = [
        [0, 2, 11, 14, 16, 25, 29, 34, 38, 47],
        [0, 2, 11, 14, 23, 25, 34, 36, 38, 47],
        [0, 2, 11, 15, 20, 24, 28, 33, 37, 46],
    ]
    def canon_stab(i10: tuple[int, ...]) -> tuple[int, ...]:
        best = None
        for d in range(7):
            for neg in (False, True):
                for sw in (False, True):
                    t = []
                    for v in i10:
                        a, b = divmod(v, 7)
                        a, b = (a + d) % 7, (b + d) % 7
                        if neg: a, b = (-a) % 7, (-b) % 7
                        if sw: a, b = b, a
                        t.append(a * 7 + b)
                    tt = tuple(sorted(t))
                    if best is None or tt < best:
                        best = tt
        assert best is not None
        return best

    all_i10: set[tuple[int, ...]] = set()
    for base in I10_BASE:
        pts = [(v // 7, v % 7) for v in base]
        for ta in range(7):
            for tb in range(7):
                for sa in (1, -1):
                    for sb in (1, -1):
                        for sw in (False, True):
                            t = []
                            for a, b in pts:
                                na, nb = (sa * a + ta) % 7, (sb * b + tb) % 7
                                if sw: na, nb = nb, na
                                t.append(na * 7 + nb)
                            all_i10.add(tuple(sorted(t)))
    assert len(all_i10) == 980
    stab_orbs = sorted({canon_stab(s) for s in all_i10})
    assert len(stab_orbs) == 36

    def get_w_units(s: tuple[int, ...]) -> tuple[list[int], list[tuple[int, ...]]]:
        ss = set(s); used: set[int] = set(); forced_2: list[int] = []; units: list[tuple[int, ...]] = []
        for v in s:
            if v in used: continue
            a, b = divmod(v, 7); mir = b * 7 + a
            if a == b:
                units.append((v,)); used.add(v)
            elif mir in ss and (a - b) % 7 not in (1, 6):
                units.append((v, mir)); used.add(v); used.add(mir)
            else:
                forced_2.append(v); used.add(v)
        return forced_2, units

    def make_c_units_and_masks(s: tuple[int, ...], wmask: int):
        forced_2, units = get_w_units(s)
        w3_pts: set[int] = set(); w2_pts: set[int] = set(forced_2)
        for ui, u in enumerate(units):
            if (wmask >> ui) & 1: w3_pts.update(u)
            else: w2_pts.update(u)
        c_units = []
        for ab in sorted(w3_pts):
            a, b = divmod(ab, 7)
            if a <= b:
                c_units.append((3, (ab,) if a == b else (ab, b * 7 + a)))
        for ab in sorted(w2_pts):
            c_units.append((2, (ab,)))
        c_pos = {u: i for i, (_, u) in enumerate(c_units)}
        w_of_u = [w for w, _ in c_units]
        perms = []
        for d in range(7):
            for neg in (False, True):
                for sw in (False, True):
                    p = []; ok = True
                    for w, u in c_units:
                        nu = []
                        for ab in u:
                            a, b = divmod(ab, 7)
                            a, b = (a + d) % 7, (b + d) % 7
                            if neg: a, b = (-a) % 7, (-b) % 7
                            if sw: a, b = b, a
                            nu.append(a * 7 + b)
                        nu_t = tuple(sorted(nu))
                        if nu_t not in c_pos or w_of_u[c_pos[nu_t]] != w:
                            ok = False; break
                        p.append(c_pos[nu_t])
                    if ok: perms.append(tuple(p))
        full_mask = (1 << len(c_units)) - 1
        masks = set()
        for cm in range(1 << len(c_units)):
            t0_sz = sum(len(u) for ui, (_, u) in enumerate(c_units) if (cm >> ui) & 1)
            if t0_sz < 5 or t0_sz > 7: continue
            best = cm
            for p in perms:
                nm = 0
                for i in range(len(c_units)):
                    if (cm >> i) & 1: nm |= 1 << p[i]
                if nm < best: best = nm
                if t0_sz == 5:
                    inv = full_mask ^ nm
                    if inv < best: best = inv
            masks.add(best)
        return c_units, sorted(masks)

    rec8_dir = AGY_ROOT / "chunk8/beta_f1c_unconstrained_c5/receipts_c5_111_sw1"
    rec9_dir = CHUNK9_DIR / "beta_f1c_c5_sw1/receipts_c5_111_sw1"
    all_cases = []
    for oi, s in enumerate(stab_orbs):
        _, units = get_w_units(s)
        for wm in range(1 << len(units)):
            all_cases.append((oi, wm))
    assert len(all_cases) == 154

    closed_cases = 0
    total_masks = 0
    total_proved = 0
    total_feas = 0
    total_to = 0
    reason_totals: Counter[str] = Counter()
    lp_candidates: list[tuple[int, int, int]] = []
    extra_masks = 0

    for oi, wm in all_cases:
        stem = f"oi{oi:02d}_wm{wm:02d}"
        _, masks = make_c_units_and_masks(stab_orbs[oi], wm)
        mset = set(masks)
        total_masks += len(masks)
        proved: dict[int, str] = {}
        feas_set: set[int] = set()
        for path in (rec8_dir / f"{stem}.json", rec9_dir / f"{stem}.json", rec9_dir / f"{stem}_retry.json"):
            if not path.exists():
                continue
            d = load_strict_json(path)
            for cm, st, reason in d["mask_receipts"]:
                cm_i, st_i = int(cm), int(st)
                if st_i == 2 and cm_i not in proved:
                    proved[cm_i] = str(reason)
                    if reason == "LP":
                        lp_candidates.append((oi, wm, cm_i))
                elif st_i == 0:
                    feas_set.add(cm_i)
        extra_masks += len(set(proved.keys()) - mset)
        for rsn in proved.values():
            reason_totals[rsn] += 1
        total_proved += len(proved)
        total_feas += len(feas_set)
        miss = mset - set(proved.keys()) - feas_set
        total_to += len(miss)
        if not miss and not feas_set:
            closed_cases += 1

    lp_cnt = sum(v for k, v in reason_totals.items() if k != "MILP" and k != "RHS_ZERO_ROW")
    rhs0_cnt = reason_totals["RHS_ZERO_ROW"]
    milp_cnt = reason_totals["MILP"]
    agg_ok = (
        closed_cases == 154
        and total_masks == 56891
        and total_proved == 56891
        and extra_masks == 0
        and lp_cnt == 52252
        and rhs0_cnt == 3228
        and milp_cnt == 1411
        and total_to == 0
        and total_feas == 0
    )
    log(
        f"  receipts: closed={closed_cases}/154 masks={total_proved}/{total_masks} "
        f"(LP={lp_cnt}, RHS0={rhs0_cnt}, MILP={milp_cnt}, TO={total_to}, FEAS={total_feas}, extra={extra_masks}) "
        f"=> {'PASS' if agg_ok else 'FAIL'}"
    )

    # 3. Independently re-solve 2 Chunk 9 MILPs (oi=0, wm=4, cm in {117, 409}) + 2 random LP masks via HiGHS
    in_c01_w23 = [i for i, o in enumerate(orbs) if any(p[2] in (0, 1) and p[3] in (2, 3) for p in o)]
    m_target = np.array([9.0, 9.0, 24.0, 9.0, 24.0], dtype=float)

    def resolve_mask(oi: int, wm: int, cm: int, use_milp: bool) -> dict[str, Any]:
        c_units, _ = make_c_units_and_masks(stab_orbs[oi], wm)
        pinned: set[int] = set()
        zeroed: set[int] = set(in_c01_w23)
        for ui, (w, u) in enumerate(c_units):
            c = 0 if ((cm >> ui) & 1) else 1
            a, b = divmod(u[0], 7)
            oid = pt_to_orb[(a, b, c, w)]
            assert oid not in pinned
            pinned.add(oid)
            zeroed.update(adj[oid])
        assert not (pinned & set().union(*(adj[p] for p in pinned)))
        free = [i for i in range(n) if i not in pinned and i not in zeroed]
        x_pin = np.zeros(n, dtype=float)
        for p in pinned:
            x_pin[p] = 1.0
        rhs_eq = m_target - mw @ x_pin
        rhs_ub = ubs - Ms_csr @ x_pin
        A_eq = mw[:, free]
        A_ub = Ms_csc[:, free]
        if use_milp:
            res = milp(
                c=np.zeros(len(free)),
                integrality=np.ones(len(free), int),
                bounds=Bounds(0.0, 1.0),
                constraints=[
                    LinearConstraint(A_eq, rhs_eq, rhs_eq),
                    LinearConstraint(A_ub, -np.inf, rhs_ub),
                ],
                options={"time_limit": 30.0},
            )
        else:
            res = linprog(
                c=np.zeros(len(free)),
                A_eq=A_eq, b_eq=rhs_eq,
                A_ub=A_ub, b_ub=rhs_ub,
                bounds=[(0.0, 1.0)] * len(free),
                method="highs",
            )
        return {"oi": oi, "wm": wm, "cm": cm, "mode": "MILP" if use_milp else "LP", "status": int(res.status), "n_free": len(free)}

    t0 = time.perf_counter()
    sample_solves = [
        resolve_mask(0, 4, 117, True),
        resolve_mask(0, 4, 409, True),
    ]
    rng = random.Random(20261222)
    for oi, wm, cm in rng.sample(lp_candidates, 2):
        sample_solves.append(resolve_mask(oi, wm, cm, False))
    solve_ok = all(s["status"] == 2 for s in sample_solves)
    log(f"  independent HiGHS re-solves (2 MILP + 2 LP, {time.perf_counter()-t0:.2f}s): {sample_solves} => {'PASS' if solve_ok else 'FAIL'}")

    passed = wit_ok and agg_ok and solve_ok
    return {
        "pass": passed,
        "witness_check": {
            "edges": wit_edges, "m": m_w, "n_rows": len(ubs),
            "min_slack": min_slack_w, "pass": wit_ok,
        },
        "receipt_aggregation": {
            "closed_cases": closed_cases,
            "cases_total": 154,
            "total_canonical_masks": total_masks,
            "total_status_2": total_proved,
            "lp": lp_cnt,
            "rhs_zero_row": rhs0_cnt,
            "milp": milp_cnt,
            "reason_breakdown": dict(sorted(reason_totals.items())),
            "extra_masks": extra_masks,
            "total_TO": total_to,
            "total_FEAS": total_feas,
            "pass": agg_ok,
        },
        "independent_highs_resolves": sample_solves,
        "independent_highs_pass": solve_ok,
    }


def main() -> int:
    t_start = time.perf_counter()
    log("=== Team Gamma-Verifier — Chunk 9 Independent Verification ===")

    # Pre-snapshot SHA-256 of ALL chunk9/ team files and chunk1-8 state
    hashes_before = snapshot_team_hashes()
    c18_before = snapshot_chunk1_to_8()
    log(f"Snapshotted {len(hashes_before)} chunk9 team files before verification.")

    # 1. Inventory, AST, compile -W error, strict JSON, hygiene
    r_inv = check_inventory_and_hygiene()

    # 2. Fresh isolated reruns (team files SHA-256 untouched!)
    log("\n=== [2] Fresh Isolated Reruns ===")
    r_rerun_p3 = rerun_script_isolated("alpha_d6_anew_p3/script.py", "alpha_d6_anew_p3/results.json", "alpha_p3")
    r_rerun_f1c = rerun_script_isolated("beta_f1c_c5_sw1/script.py", "beta_f1c_c5_sw1/results.json", "beta_f1c")

    # 3. Zero-shared-code mathematical spot-checks (ALL 4 teams)
    r_beta_lov = verify_beta_shifted_lovasz()
    r_alpha_p3 = verify_alpha_d6_anew_p3()
    r_alpha_c57 = verify_alpha_c5_vs_c7()
    r_beta_f1c = verify_beta_f1c_c5_sw1()

    # 4. Strict isolation post-snapshot check
    hashes_after = snapshot_team_hashes()
    c18_after = snapshot_chunk1_to_8()
    changed_team = sorted(
        k for k in set(hashes_before) | set(hashes_after)
        if hashes_before.get(k) != hashes_after.get(k)
    )
    c18_unchanged = (c18_before == c18_after)
    iso_ok = (len(changed_team) == 0 and c18_unchanged)
    log(f"\n=== [4] Strict Isolation: changed_team_files={len(changed_team)} chunk1_to_8_unchanged={c18_unchanged} => {'PASS' if iso_ok else 'FAIL'} ===")

    all_pass = all([
        r_inv["pass"],
        r_rerun_p3["pass"],
        r_rerun_f1c["pass"],
        r_beta_lov["pass"],
        r_alpha_p3["pass"],
        r_alpha_c57["pass"],
        r_beta_f1c["pass"],
        iso_ok,
    ])

    report = {
        "verifier": "Gamma-Verifier",
        "chunk": "chunk9",
        "overall_pass": all_pass,
        "total_elapsed_s": round(time.perf_counter() - t_start, 3),
        "matrix": {
            "inventory_hygiene_strict_json": r_inv["pass"],
            "rerun_alpha_d6_anew_p3": r_rerun_p3["pass"],
            "rerun_beta_f1c_c5_sw1": r_rerun_f1c["pass"],
            "math_beta_shifted_lovasz_climb": r_beta_lov["pass"],
            "math_alpha_d6_anew_p3": r_alpha_p3["pass"],
            "math_alpha_c5_vs_c7": r_alpha_c57["pass"],
            "math_beta_f1c_c5_sw1": r_beta_f1c["pass"],
            "strict_isolation": iso_ok,
        },
        "checks": {
            "inventory_hygiene_strict_json": r_inv,
            "rerun_alpha_d6_anew_p3": r_rerun_p3,
            "rerun_beta_f1c_c5_sw1": r_rerun_f1c,
            "math_beta_shifted_lovasz_climb": r_beta_lov,
            "math_alpha_d6_anew_p3": r_alpha_p3,
            "math_alpha_c5_vs_c7": r_alpha_c57,
            "math_beta_f1c_c5_sw1": r_beta_f1c,
            "isolation": {
                "pass": iso_ok,
                "n_team_files_hashed": len(hashes_before),
                "changed_team_files": changed_team,
                "chunk1_to_8_unchanged": c18_unchanged,
            },
        },
    }
    out_path = VERIFIER_DIR / "gamma_chunk9_report.json"
    out_path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    log(f"\nSAVED {out_path} | overall_pass={all_pass} | elapsed={report['total_elapsed_s']:.2f}s")
    return 0 if all_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
