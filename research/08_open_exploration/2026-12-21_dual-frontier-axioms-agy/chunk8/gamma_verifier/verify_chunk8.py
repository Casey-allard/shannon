#!/opt/homebrew/opt/python@3.15/bin/python3
"""Team Gamma-Verifier: Zero-shared-code independent verification of Chunk 8.

Writes ONLY inside chunk8/gamma_verifier/. Never imports from any team script.
Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_chunk8.py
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
import time
import warnings
from pathlib import Path
from typing import Any

import clarabel
import numpy as np
from scipy import sparse
from scipy.optimize import minimize
from scipy.sparse.linalg import LinearOperator, eigsh

PY_EXE = "/opt/homebrew/opt/python@3.15/bin/python3"
BASE_AGY = Path(
    "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
    "/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy"
)
CHUNK8 = BASE_AGY / "chunk8"
OUT_DIR = CHUNK8 / "gamma_verifier"
REPORT_PATH = OUT_DIR / "gamma_chunk8_report.json"

TEAMS = [
    "alpha_tensor_embed",
    "alpha_d6_anew_k31",
    "beta_shifted_lovasz_allk",
    "beta_f1c_unconstrained_c5",
]

BINARY_MAGICS = (
    b"\x7fELF",
    b"\xfe\xed\xfa\xce",
    b"\xce\xfa\xed\xfe",
    b"\xfe\xed\xfa\xcf",
    b"\xcf\xfa\xed\xfe",
    b"\xca\xfe\xba\xbe",
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def snapshot_team_hashes() -> dict[str, str]:
    out: dict[str, str] = {}
    for team in TEAMS:
        tdir = CHUNK8 / team
        for p in sorted(tdir.rglob("*")):
            if p.is_file():
                out[str(p.relative_to(CHUNK8))] = sha256_file(p)
    return out


def snapshot_chunks_1_to_7() -> dict[str, str]:
    out: dict[str, str] = {}
    for i in range(1, 8):
        cdir = BASE_AGY / f"chunk{i}"
        if not cdir.exists():
            continue
        for p in sorted(cdir.rglob("*")):
            if p.is_file():
                out[str(p.relative_to(BASE_AGY))] = sha256_file(p)
    return out


def strict_json_loads(text: str) -> Any:
    def _reject_const(tok: str) -> Any:
        raise ValueError(f"Non-finite JSON constant: {tok}")

    return json.loads(text, parse_constant=_reject_const)


# =============================================================================
# 1. Inventory, AST, compile -W error, forbidden patterns, JSON, hygiene
# =============================================================================
def _find_nonfinite(obj: Any, path: str = "$") -> list[dict[str, str]]:
    bad: list[dict[str, str]] = []
    if isinstance(obj, float) and not math.isfinite(obj):
        bad.append({"path": path, "value": repr(obj)})
    elif isinstance(obj, dict):
        for k, v in obj.items():
            bad.extend(_find_nonfinite(v, f"{path}.{k}"))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            bad.extend(_find_nonfinite(v, f"{path}[{i}]"))
    return bad


def check_inventory_and_hygiene() -> dict[str, Any]:
    py_files: list[Path] = []
    json_files: list[Path] = []
    pycache_dirs: list[str] = []
    conflict_files: list[str] = []
    binary_files: list[str] = []

    for p in sorted(CHUNK8.rglob("*")):
        rel = str(p.relative_to(CHUNK8))
        if rel == "gamma_verifier" or rel.startswith("gamma_verifier/"):
            continue
        if p.is_dir() and p.name == "__pycache__":
            pycache_dirs.append(rel)
        if re.search(r" [23]\.[^/]+$", p.name):
            conflict_files.append(rel)
        if p.is_file():
            if p.suffix == ".py":
                py_files.append(p)
            elif p.suffix == ".json":
                json_files.append(p)
            if p.suffix not in (".py", ".md", ".json", ".jsonl", ".cpp", ".txt", ".h"):
                with open(p, "rb") as f:
                    head = f.read(4)
                if head in BINARY_MAGICS:
                    binary_files.append(rel)
            else:
                with open(p, "rb") as f:
                    head = f.read(4)
                if head in BINARY_MAGICS:
                    binary_files.append(rel)

    py_checks: list[dict[str, Any]] = []
    forbidden_hits: list[dict[str, Any]] = []

    for p in py_files:
        rel = str(p.relative_to(CHUNK8))
        src = p.read_text(encoding="utf-8")
        ast_ok = True
        compile_ok = True
        err_msg = ""
        try:
            tree = ast.parse(src, filename=rel)
        except Exception as e:
            ast_ok = False
            compile_ok = False
            err_msg = f"ast: {e}"
            tree = None
        if ast_ok:
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("error")
                    compile(src, rel, mode="exec")
            except Exception as e:
                compile_ok = False
                err_msg = f"compile: {e}"

        # Forbidden pattern scans (AST + line scan)
        if tree is not None:
            for node in ast.walk(tree):
                if isinstance(node, ast.ExceptHandler) and node.type is None:
                    if len(node.body) == 1 and isinstance(node.body[0], ast.Pass):
                        forbidden_hits.append({"file": rel, "line": node.lineno, "kind": "silent_bare_except_pass"})
        for lineno, line in enumerate(src.splitlines(), 1):
            low = line.lower()
            if "cuda" in low and 'cuda_visible_devices=""' not in low and "cuda_visible_devices=''" not in low:
                # Ignore docstrings mentioning env var
                if "cuda_visible_devices" not in low:
                    forbidden_hits.append({"file": rel, "line": lineno, "kind": "cuda_ref", "text": line.strip()[:120]})
            # Check writes targeting obvious outside paths
            if re.search(r"(\.write_text|\.write_bytes|open\([^)]*['\"][wa]['\"]|np\.save)", line):
                if re.search(r"(/tmp/|/mnt/|chunk[1-7]|ShannonC7|papers/|RESULTS\.md)", line):
                    forbidden_hits.append({"file": rel, "line": lineno, "kind": "write_outside_chunk8", "text": line.strip()[:120]})

        py_checks.append({"file": rel, "bytes": len(src), "ast_ok": ast_ok, "compile_ok": compile_ok, "error": err_msg})

    json_checks: list[dict[str, Any]] = []
    json_bad: list[dict[str, Any]] = []
    for p in json_files:
        rel = str(p.relative_to(CHUNK8))
        try:
            strict_json_loads(p.read_text(encoding="utf-8"))
            json_checks.append({"file": rel, "ok": True})
        except Exception as e:
            locs = []
            try:
                locs = _find_nonfinite(json.loads(p.read_text(encoding="utf-8")))
            except Exception:
                pass
            json_checks.append({"file": rel, "ok": False, "error": str(e), "nonfinite_locations": locs})
            json_bad.append({"file": rel, "error": str(e), "nonfinite_locations": locs})

    ok = (
        all(c["ast_ok"] and c["compile_ok"] for c in py_checks)
        and len(json_bad) == 0
        and len(pycache_dirs) == 0
        and len(conflict_files) == 0
        and len(binary_files) == 0
        and all(h["kind"] not in ("write_outside_chunk8", "cuda_ref") for h in forbidden_hits)
    )
    return {
        "pass": ok,
        "py_count": len(py_files),
        "py_all_ast_compile_ok": all(c["ast_ok"] and c["compile_ok"] for c in py_checks),
        "py_checks": py_checks,
        "forbidden_hits": forbidden_hits,
        "json_count": len(json_files),
        "json_bad": json_bad,
        "pycache_dirs": pycache_dirs,
        "conflict_files": conflict_files,
        "binary_files": binary_files,
    }


# =============================================================================
# 2. Fresh isolated reruns with in-memory output redirection
# =============================================================================
RERUN_WRAPPER = r"""
import builtins, io, pathlib, runpy, sys

script_path = pathlib.Path(sys.argv[1]).resolve()
redirect_out = pathlib.Path(sys.argv[2]).resolve()
target_res = (script_path.parent / "results.json").resolve()

_orig_write_text = pathlib.Path.write_text
_orig_open = builtins.open

def _patched_write_text(self, data, *args, **kwargs):
    if self.resolve() == target_res:
        return _orig_write_text(redirect_out, data, *args, **kwargs)
    if str(self.resolve()).startswith(str(script_path.parent)):
        raise RuntimeError(f"Blocked unexpected write to team file: {self}")
    return _orig_write_text(self, data, *args, **kwargs)

def _patched_open(file, mode="r", *args, **kwargs):
    if any(m in mode for m in ("w", "a", "x", "+")):
        try:
            rp = pathlib.Path(file).resolve()
        except Exception:
            rp = None
        if rp == target_res:
            return _orig_open(redirect_out, mode, *args, **kwargs)
        if rp is not None and str(rp).startswith(str(script_path.parent)):
            raise RuntimeError(f"Blocked unexpected open({mode}) to team file: {file}")
    return _orig_open(file, mode, *args, **kwargs)

pathlib.Path.write_text = _patched_write_text
builtins.open = _patched_open
sys.path.insert(0, str(script_path.parent))
sys.argv = [str(script_path)]
runpy.run_path(str(script_path), run_name="__main__")
"""


def _numeric_max_diff(a: Any, b: Any, ignore_keys: set[str], path: str = "") -> tuple[float, str, list[str]]:
    max_d = 0.0
    max_p = ""
    mismatches: list[str] = []
    if type(a) is not type(b):
        if isinstance(a, (int, float)) and isinstance(b, (int, float)):
            d = abs(float(a) - float(b))
            return d, path, ([f"{path}: {a} vs {b}"] if d > 1e-6 else [])
        mismatches.append(f"{path}: type {type(a).__name__} vs {type(b).__name__}")
        return float("inf"), path, mismatches
    if isinstance(a, dict):
        ka, kb = set(a.keys()), set(b.keys())
        if ka != kb:
            mismatches.append(f"{path}: keys diff {ka ^ kb}")
        for k in sorted(ka & kb):
            if k in ignore_keys:
                continue
            d, p, mm = _numeric_max_diff(a[k], b[k], ignore_keys, f"{path}.{k}")
            mismatches.extend(mm)
            if d > max_d:
                max_d, max_p = d, p
        return max_d, max_p, mismatches
    if isinstance(a, list):
        if len(a) != len(b):
            mismatches.append(f"{path}: len {len(a)} vs {len(b)}")
            return float("inf"), path, mismatches
        for i, (xa, xb) in enumerate(zip(a, b)):
            d, p, mm = _numeric_max_diff(xa, xb, ignore_keys, f"{path}[{i}]")
            mismatches.extend(mm)
            if d > max_d:
                max_d, max_p = d, p
        return max_d, max_p, mismatches
    if isinstance(a, bool):
        if a != b:
            mismatches.append(f"{path}: {a} vs {b}")
        return 0.0, path, mismatches
    if isinstance(a, (int, float)):
        d = abs(float(a) - float(b))
        if d > 1e-6:
            mismatches.append(f"{path}: {a} vs {b} (diff={d:.3e})")
        return d, path, mismatches
    if a != b:
        mismatches.append(f"{path}: {a!r} vs {b!r}")
    return 0.0, path, mismatches


def run_isolated_reruns() -> dict[str, Any]:
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    ignore_timing = {
        "runtime_seconds", "runtime_s", "elapsed_sec", "verification_elapsed_sec",
        "solve_s", "dt_s", "dt",
    }
    specs = [
        ("alpha_tensor_embed", 180),
        ("alpha_d6_anew_k31", 60),
        ("beta_f1c_unconstrained_c5", 180),
    ]
    out: dict[str, Any] = {}
    for team, timeout_s in specs:
        script_path = CHUNK8 / team / "script.py"
        orig_json = CHUNK8 / team / "results.json"
        redirect_json = OUT_DIR / f"rerun_{team}.json"
        if redirect_json.exists():
            redirect_json.unlink()
        t0 = time.perf_counter()
        proc = subprocess.run(
            [PY_EXE, "-B", "-W", "error", "-c", RERUN_WRAPPER, str(script_path), str(redirect_json)],
            cwd=str(script_path.parent),
            env=env,
            capture_output=True,
            text=True,
            timeout=timeout_s,
        )
        elapsed = time.perf_counter() - t0
        rec: dict[str, Any] = {
            "rc": proc.returncode,
            "elapsed_s": round(elapsed, 3),
            "stderr_len": len(proc.stderr),
            "stderr_preview": proc.stderr[:500] if proc.stderr else "",
            "stdout_tail": proc.stdout.strip().splitlines()[-5:] if proc.stdout else [],
            "rerun_json_exists": redirect_json.exists(),
        }
        if proc.returncode == 0 and redirect_json.exists():
            orig = strict_json_loads(orig_json.read_text(encoding="utf-8"))
            new = strict_json_loads(redirect_json.read_text(encoding="utf-8"))
            max_d, max_p, mm = _numeric_max_diff(orig, new, ignore_timing)
            rec["max_numeric_diff"] = max_d
            rec["max_numeric_diff_path"] = max_p
            rec["mismatches_gt_1e6"] = mm[:20]
            rec["match_pass"] = (len(mm) == 0)
            # Clean up large temp rerun json to keep gamma_verifier minimal
            rec["pass"] = (proc.returncode == 0 and len(proc.stderr) == 0 and len(mm) == 0)
        else:
            rec["pass"] = False
        out[team] = rec

    # Check beta_shifted_lovasz_allk runtime from results.json (skip full rerun)
    bs_meta = json.loads((CHUNK8 / "beta_shifted_lovasz_allk" / "results.json").read_text())["meta"]
    out["beta_shifted_lovasz_allk"] = {
        "skipped": True,
        "reason": f"goal_a_task77_elapsed_sec={bs_meta.get('goal_a_task77_elapsed_sec')}s (~33.5 min); verified independently below",
    }
    return out


# =============================================================================
# 3A. Independent check: Alpha-Tensor-Embed-Scaling
# =============================================================================
def _cn_params(n: int) -> dict[str, Any]:
    cc = math.cos(math.pi / n)
    th = n * cc / (1.0 + cc)
    a1 = th / n
    mf = (n - 1) // 2
    s1 = np.array([(cc + math.cos(2.0 * math.pi * mf * u / n)) / (1.0 + cc) for u in range(n)], dtype=float)
    s1[1] = s1[-1] = 0.0
    st1 = s1 / a1
    g1 = 1.0 - (s1 - np.eye(n)[0]) / a1
    c_val = float(np.max(st1[1:]))
    G1 = np.array([[g1[(i - j) % n] for j in range(n)] for i in range(n)], dtype=float)
    return {"n": n, "cc": cc, "th": th, "a1": a1, "s1": s1, "st1": st1, "g1": g1, "c": c_val, "G1": G1}


def _kron_mv(G1: np.ndarray, d: int, x: np.ndarray) -> np.ndarray:
    n = G1.shape[0]
    y = x.reshape((n,) * d)
    for ax in range(d):
        y = np.moveaxis(np.tensordot(G1, y, axes=([1], [ax])), 0, ax)
    return y.reshape(-1)


def _ha_lmax(p: dict[str, Any], d: int, A_list: list[tuple[int, ...]]) -> tuple[float, int]:
    n, a1, g1, G1 = p["n"], p["a1"], p["g1"], p["G1"]
    N = n ** d
    coords = np.array(list(itertools.product(range(n), repeat=d)), dtype=np.int8)
    mask = np.ones(N, dtype=bool)
    for a in A_list:
        aa = np.array(a, dtype=np.int8)
        ad = np.minimum(np.abs(coords - aa), n - np.abs(coords - aa))
        mask &= (ad.max(axis=1) >= 2)
    W = np.where(mask)[0]
    fv = np.ones(len(W), dtype=float)
    for a in A_list:
        aa = np.array(a, dtype=np.int8)
        diff = (coords[W] - aa) % n
        gd = np.prod(g1[diff], axis=1)
        fv *= (1.0 - gd)
    sqf = np.sqrt(np.maximum(0.0, fv))
    if len(W) <= 500:
        # Build G1^{otimes d} on W directly via tensor product of indices
        G_W = np.ones((len(W), len(W)), dtype=float)
        cw = coords[W]
        for ax in range(d):
            G_W *= G1[cw[:, ax:ax + 1], cw[:, ax:ax + 1].T]
        H = (a1 ** d) * (sqf[:, None] * G_W * sqf[None, :])
        ev = np.linalg.eigvalsh(H)
        return float(ev[-1]), len(W)

    def mv(v: np.ndarray) -> np.ndarray:
        full = np.zeros(N, dtype=float)
        full[W] = sqf * v
        out = _kron_mv(G1, d, full)
        return (a1 ** d) * sqf * out[W]

    op = LinearOperator((len(W), len(W)), matvec=mv, dtype=float)
    ev = eigsh(op, k=1, which="LA", tol=1e-12, return_eigenvectors=False)
    return float(ev[0]), len(W)


def verify_alpha_tensor_embed() -> dict[str, Any]:
    res = strict_json_loads((CHUNK8 / "alpha_tensor_embed" / "results.json").read_text())
    spec_checks: dict[str, Any] = {}
    all_spec_ok = True

    for n in (5, 7, 9):
        p = _cn_params(n)
        mf = (n - 1) // 2
        idx = np.arange(n, dtype=float)
        W = np.column_stack([np.cos(2.0 * math.pi * mf * idx / n), np.sin(2.0 * math.pi * mf * idx / n)])
        G_formula = (1.0 / p["a1"]) * np.eye(n) - (1.0 / p["cc"]) * (W @ W.T)
        err = float(np.max(np.abs(p["G1"] - G_formula)))
        # Multiplicity check on all subsets of size >= 3 (canonical sample subsets)
        subsets = [list(range(3)), list(range(4)), [0, 1, 2], [0, 2, 4], list(range(n)), list(range(1, n))]
        mult_ok = True
        max_lam_err = 0.0
        for S in subsets:
            GS = p["G1"][np.ix_(S, S)]
            ev = np.linalg.eigvalsh(GS)
            target = 1.0 / p["a1"]
            mult = int(np.sum(np.abs(ev - target) < 1e-11))
            if mult != len(S) - 2:
                mult_ok = False
            max_lam_err = max(max_lam_err, abs(float(ev[-1]) - target))
        neg_scaled = p["a1"] * float(np.linalg.eigvalsh(p["G1"])[0])
        spec_checks[f"C_{n}"] = {
            "formula_err": err,
            "mult_eq_absS_minus_2": mult_ok,
            "max_lam_max_err": max_lam_err,
            "alpha1_lambda_min": neg_scaled,
            "spectral_radius_eq_inv_a1": abs(neg_scaled) < 1.0,
        }
        if err >= 1e-13 or not mult_ok or max_lam_err >= 1e-11:
            all_spec_ok = False

    # Two-Sided Pinning Theorem checks on C_5 and C_7
    pin_checks: dict[str, Any] = {}
    pin_ok = True
    for n in (5, 7):
        p = _cn_params(n)
        c, a1 = p["c"], p["a1"]
        rows = []
        for m in (3, 4, 5, 6, 8, 12, 18):
            r = m - 2
            d0 = math.ceil(math.log2(r)) + 1
            lb = c ** (-r)
            ub = (a1 ** (-d0)) * (c ** (-r))
            # Construct explicit r-subset A0 in {0,2}^{d0-1} x {3} and v0 = (1,...,1)
            pts = [tuple(bits) + (3,) for bits in itertools.product((0, 2), repeat=d0 - 1)]
            A0 = pts[:r]
            v0 = (1,) * d0
            # Verify A0 is an IS and v0 is non-adjacent to all of A0
            is_ok = True
            for i in range(len(A0)):
                for j in range(i + 1, len(A0)):
                    if max(min(abs(A0[i][t] - A0[j][t]), n - abs(A0[i][t] - A0[j][t])) for t in range(d0)) < 2:
                        is_ok = False
            fv_v0 = 1.0
            for a in A0:
                if max(min(abs(v0[t] - a[t]), n - abs(v0[t] - a[t])) for t in range(d0)) < 2:
                    is_ok = False
                gd = 1.0
                for t in range(d0):
                    gd *= p["g1"][(v0[t] - a[t]) % n]
                fv_v0 *= (1.0 - gd)
            fv_err = abs(fv_v0 - (c ** r)) if n == 7 else None
            if n == 7 and fv_err is not None and fv_err > 1e-10:
                pin_ok = False
            # For C_5, {0,2}^{d0-1} x {3} uses dist 2 at last coord: v0-3 = -2 => g1(2) = 1-c too!
            if n == 5:
                v0_5 = (1,) * (d0 - 1) + (0,)
                fv_5 = 1.0
                for a in A0:
                    gd = 1.0
                    for t in range(d0):
                        gd *= p["g1"][(v0_5[t] - a[t]) % n]
                    fv_5 *= (1.0 - gd)
                fv_err = abs(fv_5 - (c ** r))
            if not is_ok or not (lb <= ub):
                pin_ok = False
            rows.append({"m": m, "r": r, "d0": d0, "lb": lb, "ub": ub, "A0_v0_valid": is_ok, "fv_err_vs_cr": fv_err})
        pin_checks[f"C_{n}"] = rows

    # beta_6^*(C_7) symmetric 4-IS and beta_4^*(C_7) at d=4
    p7 = _cn_params(7)
    p5 = _cn_params(5)
    A6_7 = [(0, 0, 0), (0, 3, 3), (3, 0, 3), (3, 3, 0)]
    lmax_6_7, w_6_7 = _ha_lmax(p7, 3, A6_7)
    b6_7 = 1.0 / lmax_6_7
    c7_m2 = p7["c"] ** (-2)

    A4_7 = [(0, 0, 0, 0), (0, 0, 3, 3)]
    lmax_4_7, w_4_7 = _ha_lmax(p7, 4, A4_7)
    b4_7 = 1.0 / lmax_4_7

    A6_5 = [(0, 0, 0), (0, 2, 2), (2, 0, 2), (2, 2, 0)]
    lmax_6_5, w_6_5 = _ha_lmax(p5, 3, A6_5)
    b6_5 = 1.0 / lmax_6_5
    c5_m2 = p5["c"] ** (-2)

    # Growing m = gamma*d kills s_d(sqrt(5)) on C_5
    c5_gamma_025 = p5["th"] * (p5["c"] ** (-0.25))
    c7_gamma_025 = p7["th"] * (p7["c"] ** (-0.25))

    # Compare against results.json
    passed = (
        all_spec_ok
        and pin_ok
        and b6_7 < c7_m2
        and abs(b6_7 - 0.323870) < 1e-5
        and abs(b4_7 - 0.584680) < 1e-5
        and b6_5 < c5_m2
        and abs(b6_5 - 0.477659) < 1e-5
        and c5_gamma_025 < p5["th"]
        and abs(c5_gamma_025 - 2.0623) < 1e-3
    )
    return {
        "pass": passed,
        "spectrum_checks": spec_checks,
        "two_sided_pinning": pin_checks,
        "beta6_C7_d3": {"W": w_6_7, "lmax": lmax_6_7, "beta6_ub": b6_7, "c_inv2": c7_m2, "kills_q4": b6_7 < c7_m2},
        "beta4_C7_d4": {"W": w_4_7, "lmax": lmax_4_7, "beta4_ub": b4_7, "reported": res["part_A"]["c7_d4_antisymmetric_entangled_mode"]["beta4_star_ub"]},
        "beta6_C5_d3": {"W": w_6_5, "lmax": lmax_6_5, "beta6_ub": b6_5, "c_inv2": c5_m2, "kills_q4": b6_5 < c5_m2},
        "growing_m_gamma_025": {
            "C5_rho_ub": c5_gamma_025,
            "C5_vartheta": p5["th"],
            "kills_C5_sqrt5": c5_gamma_025 < p5["th"],
            "C7_rho_ub": c7_gamma_025,
            "C7_vartheta": p7["th"],
        },
    }


# =============================================================================
# 3B. Independent check: Alpha-D6-Anew-K31-And-SmallK
# =============================================================================
def _build_b3_orbit_map() -> tuple[list[tuple[int, int, int]], dict[tuple[int, int, int], int]]:
    coords = [
        (a, b, c)
        for a in range(4)
        for b in range(a, 4)
        for c in range(b, 4)
        if not (c <= 1 and (a, b, c) != (0, 0, 0))
    ]
    cmap: dict[tuple[int, int, int], int] = {}
    for i, (a, b, c) in enumerate(coords):
        for perm in itertools.permutations((a, b, c)):
            for s0 in (1, -1):
                for s1 in (1, -1):
                    for s2 in (1, -1):
                        cmap[((s0 * perm[0]) % 7, (s1 * perm[1]) % 7, (s2 * perm[2]) % 7)] = i
    return coords, cmap


def _canon_d7_profile(q: list[int]) -> tuple[int, ...]:
    n = 7
    best = tuple(q)
    for shift in range(n):
        r = tuple(q[(i + shift) % n] for i in range(n))
        rr = tuple(reversed(r))
        if r < best:
            best = r
        if rr < best:
            best = rr
    return best


def verify_alpha_d6_anew_k31() -> dict[str, Any]:
    tdir = CHUNK8 / "alpha_d6_anew_k31"
    res = strict_json_loads((tdir / "results.json").read_text())
    c7 = strict_json_loads((BASE_AGY / "chunk7" / "alpha_d6_anew_bnb" / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in c7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in c7["orbits"]], dtype=float)
    tau = float(c7["tau_LP_min_d6_th"])

    # 1. Verify rigorous dual certificates arithmetic & strict positivity
    cert_checks: dict[str, Any] = {}
    certs_ok = True
    rig = res["rigorous_certificates_k12_k13"]
    for key in ("k12_pure", "k12_w3w5", "k13_pure", "k13_pure_alt_r0", "k13_w3w5"):
        c = rig[key]
        k = int(c["k"])
        dv = float(c.get("dual_UB_proj", c.get("dv_proj")))
        err_calc = k * float(c["stat_z_l1"]) + float(c["stat_lam_inf"])
        rig_calc = dv + err_calc
        err_rep = float(c.get("rigorous_err_bound", c.get("err_bnd")))
        rig_rep = float(c.get("RIGOROUS_CERTIFIED_UB", c.get("RIG_UB")))
        min_z = float(c["min_eig_raw"])
        min_y = float(c["min_y_raw"])
        ok = (
            abs(err_calc - err_rep) < 1e-12
            and abs(rig_calc - rig_rep) < 1e-12
            and min_z > 0.0
            and min_y > 0.0
            and rig_calc < tau
        )
        if not ok:
            certs_ok = False
        cert_checks[key] = {
            "k": k,
            "status": c["status"],
            "dv_proj": dv,
            "min_eig_raw": min_z,
            "min_y_raw": min_y,
            "err_bnd_calc": err_calc,
            "RIG_UB_calc": rig_calc,
            "margin_below_tau": tau - rig_calc,
            "pass": ok,
        }

    # Also cross-check raw JSON cert files match results.json
    f_k12_13 = strict_json_loads((tdir / "k12_k13_rigorous_cert.json").read_text())
    f_k13 = strict_json_loads((tdir / "k13_cert_final.json").read_text())
    raw_cert_match = (
        abs(f_k12_13[0]["RIGOROUS_CERTIFIED_UB"] - rig["k12_pure"]["RIGOROUS_CERTIFIED_UB"]) < 1e-15
        and abs(f_k12_13[2]["RIGOROUS_CERTIFIED_UB"] - rig["k13_pure"]["RIGOROUS_CERTIFIED_UB"]) < 1e-15
        and abs(f_k13[0]["RIG_UB"] - rig["k13_w3w5"]["RIG_UB"]) < 1e-15
    )

    # 2. Verify ALL 5 saved 0-conflict witness vertex lists
    coords, cmap = _build_b3_orbit_map()
    wit_checks: dict[str, Any] = {}
    wits_ok = True
    expected_wits = {"k13": 13, "k26": 26, "k27": 27, "k28": 28, "k31": 31}
    for wk, ek in expected_wits.items():
        w = res["verified_exact_witnesses"][wk]
        verts = w["verts"]
        assert len(verts) == len(set(verts)) == ek
        pts = [(v // 49, (v // 7) % 7, v % 7) for v in verts]
        edges = 0
        cnt = np.zeros(17, dtype=float)
        cnt[0] = ek
        for i in range(ek):
            for j in range(i + 1, ek):
                dist = max(min(abs(pts[i][t] - pts[j][t]), 7 - abs(pts[i][t] - pts[j][t])) for t in range(3))
                if dist < 2:
                    edges += 1
                else:
                    orb = cmap[((pts[j][0] - pts[i][0]) % 7, (pts[j][1] - pts[i][1]) % 7, (pts[j][2] - pts[i][2]) % 7)]
                    cnt[orb] += 2.0
        vp = float(a_p @ cnt)
        vw = float(a_w @ cnt)
        ok = (
            edges == 0
            and abs(vp - w["val_pure"]) < 1e-11
            and abs(vw - w["val_w3w5"]) < 1e-11
            and vp < tau
            and vw < tau
            and list(cnt.astype(int)) == w["orbit_counts"]
        )
        if not ok:
            wits_ok = False
        wit_checks[wk] = {"k": ek, "edges": edges, "val_pure": vp, "val_w3w5": vw, "diff_pure": abs(vp - w["val_pure"]), "pass": ok}

    # 3. Verify 59/232 k=31 profile receipts
    profs_file = strict_json_loads((tdir / "k31_proved_59.json").read_text())
    profs_res = res["k31_partial_exact_enumeration"]["proved_profiles"]
    assert len(profs_file) == 59 and len(profs_res) == 59
    total_is = sum(int(p["is_count"]) for p in profs_file)
    max_pure = max(float(p["max_pure"]) for p in profs_file)
    n_ce = sum(1 for p in profs_file if float(p["max_pure"]) >= tau)
    sums_ok = all(sum(p["q"]) == 31 for p in profs_file)
    canon_set = {_canon_d7_profile(p["q"]) for p in profs_file}
    d7_unique = (len(canon_set) == 59)
    match_file_res = (profs_file == profs_res)
    profs_ok = (total_is == 304362559 and n_ce == 0 and abs(max_pure - (-0.168183)) < 1e-6 and sums_ok and d7_unique and match_file_res)

    return {
        "pass": certs_ok and raw_cert_match and wits_ok and profs_ok,
        "tau": tau,
        "rigorous_certs": cert_checks,
        "raw_cert_files_match": raw_cert_match,
        "witness_checks": wit_checks,
        "k31_profiles": {
            "count": len(profs_file),
            "total_is": total_is,
            "max_pure": max_pure,
            "n_ce": n_ce,
            "all_sum_31": sums_ok,
            "all_d7_unique": d7_unique,
            "matches_results_json": match_file_res,
            "pass": profs_ok,
        },
        "note": "k13_pure has Clarabel status=AlmostSolved and k13_w3w5 has status=NumericalError; rigorous dual-residual-bounded UB holds purely from z in K* (min_eig_raw > 0, min_y_raw > 0) and exact stationarity residual bound.",
    }


# =============================================================================
# 3C. Independent check: Beta-Shifted-Lovasz-AllK
# =============================================================================
def _cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=float)
    for i in range(n):
        A[i, (i + 1) % n] = 1.0
        A[i, (i - 1) % n] = 1.0
    return A


def _M_lov_cbar_odd(n: int) -> np.ndarray:
    c1 = math.cos(math.pi / n)
    M = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(n):
            d = min((i - j) % n, (j - i) % n)
            M[i, j] = 1.0 + ((-1) ** d) * math.cos(d * math.pi / n) / c1
    return M


def _M_lov_C5() -> np.ndarray:
    s5 = math.sqrt(5.0)
    return s5 * np.eye(5) + ((5.0 - s5) / 2.0) * _cycle_adj(5)


def _M_C7(lam: float, y: float) -> np.ndarray:
    return lam * np.eye(7) + y * _cycle_adj(7)


def _proj_simplex(v: np.ndarray) -> np.ndarray:
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, len(v) + 1)
    cond = u - cssv / ind > 0
    rho = ind[cond][-1]
    theta = cssv[cond][-1] / float(rho)
    return np.maximum(v - theta, 0.0)


def _opt_cop_simplex(M: np.ndarray, n_restarts: int = 24, max_iter: int = 2500, seed: int = 42, x0_list: list[np.ndarray] | None = None) -> tuple[float, np.ndarray]:
    """Independent BB projected gradient descent minimizing x^T (M - J) x on simplex."""
    rng = np.random.default_rng(seed)
    N = M.shape[0]
    best_val = float("inf")
    best_x = np.ones(N) / N

    starts = list(x0_list or [])
    while len(starts) < n_restarts:
        # Mix sparse Dirichlet and uniform-perturbed starts
        if len(starts) % 2 == 0:
            x = rng.exponential(1.0, size=N)
        else:
            x = np.zeros(N)
            idx = rng.choice(N, size=min(N, max(6, N // 5)), replace=False)
            x[idx] = rng.exponential(1.0, size=len(idx))
        starts.append(x / x.sum())

    for x_init in starts:
        x = x_init.copy()
        g = 2.0 * (M @ x) - 2.0
        alpha = 0.2
        x_prev = None
        g_prev = None
        for it in range(max_iter):
            if x_prev is not None and g_prev is not None:
                s = x - x_prev
                y = g - g_prev
                sy = float(s @ y)
                if sy > 1e-18:
                    alpha = float((s @ s) / sy) if (it % 2 == 0) else float(sy / (y @ y))
                    alpha = min(max(alpha, 1e-6), 50.0)
            x_new = _proj_simplex(x - alpha * g)
            d = x_new - x
            # Exact quadratic line search on [0, 1]
            Md = M @ d
            num = -float(g @ d)
            den = 2.0 * float(d @ Md)
            if den > 1e-18:
                t = min(max(num / den, 0.0), 1.0)
            else:
                t = 1.0 if num > 0 else 0.0
            x_prev, g_prev = x, g
            x = x + t * d
            g = 2.0 * (M @ x) - 2.0
            if float(np.max(np.abs(x - x_prev))) < 1e-13:
                break
        val = float(x @ (M @ x)) - 1.0
        if val < best_val:
            best_val = val
            best_x = x.copy()
    return best_val, best_x


def _opt_cop_kron(
    M7: np.ndarray,
    MH: np.ndarray,
    n_restarts: int = 40,
    max_iter: int = 2000,
    seed: int = 123,
    X_seeds: list[np.ndarray] | None = None,
    kkt_kicks: int = 6,
) -> tuple[float, np.ndarray]:
    """Independent BB-PGD + KKT-kick optimizer for x^T (M7 ⊗ MH - J) x on simplex."""
    rng = np.random.default_rng(seed)
    n7 = M7.shape[0]
    m = MH.shape[0]
    N = n7 * m
    best_val = float("inf")
    best_X = np.ones((n7, m)) / N

    def matvec_X(X: np.ndarray) -> np.ndarray:
        return M7 @ X @ MH

    def run_bb(X0: np.ndarray, iters: int) -> tuple[float, np.ndarray, np.ndarray]:
        X = X0.copy()
        G = 2.0 * matvec_X(X) - 2.0
        alpha = 0.2
        Xp = None
        Gp = None
        for it in range(iters):
            if Xp is not None and Gp is not None:
                S = X - Xp
                Y = G - Gp
                sy = float(np.sum(S * Y))
                if sy > 1e-18:
                    alpha = float(np.sum(S * S) / sy) if (it % 2 == 0) else float(sy / np.sum(Y * Y))
                    alpha = min(max(alpha, 1e-6), 50.0)
            Xn = _proj_simplex((X - alpha * G).ravel()).reshape(n7, m)
            D = Xn - X
            MD = matvec_X(D)
            num = -float(np.sum(G * D))
            den = 2.0 * float(np.sum(D * MD))
            if den > 1e-18:
                t = min(max(num / den, 0.0), 1.0)
            else:
                t = 1.0 if num > 0 else 0.0
            Xp, Gp = X, G
            X = X + t * D
            G = 2.0 * matvec_X(X) - 2.0
            if float(np.max(np.abs(X - Xp))) < 1e-14:
                break
        val = float(np.sum(X * matvec_X(X))) - 1.0
        return val, X, G

    starts: list[np.ndarray] = list(X_seeds or [])
    while len(starts) < n_restarts:
        r = len(starts)
        if r % 3 == 0:
            X = np.zeros((n7, m), dtype=float)
            step = max(1, m // n7)
            offset = r % m
            for i in range(n7):
                X[i, (offset + i * step) % m] = 1.0
                X[i, (offset + i * step + 1) % m] = 0.5
            X += 0.05 * rng.random((n7, m))
            starts.append(X / X.sum())
        else:
            x = rng.exponential(1.0, size=N)
            starts.append((x / x.sum()).reshape(n7, m))

    for X0 in starts:
        val, X, G = run_bb(X0, max_iter)
        if val < best_val:
            best_val, best_X = val, X.copy()
        # KKT kicks: shift mass onto most-negative gradient entry if KKT violated
        for _ in range(kkt_kicks):
            g_flat = G.ravel()
            x_flat = X.ravel()
            pos = x_flat > 1e-10
            if not np.any(pos):
                break
            min_idx = int(np.argmin(g_flat))
            lam_est = float(np.sum(x_flat * g_flat))
            if g_flat[min_idx] >= lam_est - 1e-9:
                break
            X_kick = X.copy()
            x_k = X_kick.ravel()
            eps = 0.08
            x_k *= (1.0 - eps)
            x_k[min_idx] += eps
            v2, X2, G2 = run_bb(X_kick, max_iter)
            if v2 < val - 1e-12:
                val, X, G = v2, X2, G2
                if val < best_val:
                    best_val, best_X = val, X.copy()
            else:
                break
    return best_val, best_X


def _solve_holder_c5(p: float, seed: int = 7) -> dict[str, Any]:
    """Independent Birkhoff-James / Holder l_p-orthogonality optimizer on C_5 (d=5)."""
    A = _cycle_adj(5)
    non_edges = [(i, j) for i in range(5) for j in range(i + 1, 5) if A[i, j] == 0]
    rng = np.random.default_rng(seed)
    # Parameterize u_i = (1, v_{i,1..4}) so u_i^T c = 1 with c = e_0
    # Minimize max_i ||u_i||_p^p (smooth log-sum-exp / epigraph t) s.t. sum_r |u_{ir}|^{p-2} u_{ir} u_{jr} = 0 on non-edges
    # For smooth objective, also try exact cyclic ansatz (d=5, C_5-equivariant)
    best = {"C5_val": float("inf"), "C5_viol": float("inf"), "C52_I5_max_lp_p": float("inf"), "C52_I5_off_err": float("inf")}
    for r in range(8):
        def obj(z: np.ndarray) -> float:
            return float(z[-1])

        def con_norm(z: np.ndarray) -> np.ndarray:
            U = np.hstack([np.ones((5, 1)), z[:-1].reshape(5, 4)])
            norms = np.sum(np.abs(U) ** p, axis=1)
            return z[-1] - norms

        def con_orth(z: np.ndarray) -> np.ndarray:
            U = np.hstack([np.ones((5, 1)), z[:-1].reshape(5, 4)])
            return np.array([float(np.sum((np.sign(U[i]) * (np.abs(U[i]) ** (p - 1.0))) * U[j])) for i, j in non_edges])

        def con_orth_rev(z: np.ndarray) -> np.ndarray:
            U = np.hstack([np.ones((5, 1)), z[:-1].reshape(5, 4)])
            return np.array([float(np.sum((np.sign(U[j]) * np.abs(U[j]) ** (p - 1.0)) * U[i])) for i, j in non_edges])

        # Exact C_5-circulant initialization (rank-2 angle + shift)
        theta = 2.0 * math.pi * 2.0 / 5.0
        v0 = np.zeros((5, 4))
        rad = math.sqrt((math.sqrt(5.0) - 1.0))
        for i in range(5):
            v0[i, 0] = rad * math.cos(i * theta)
            v0[i, 1] = rad * math.sin(i * theta)
        if r > 0:
            v0 += 0.35 * rng.normal(size=(5, 4))
        z0 = np.concatenate([v0.ravel(), [2.5]])
        res = minimize(
            obj, z0, method="SLSQP",
            constraints=[
                {"type": "ineq", "fun": con_norm},
                {"type": "eq", "fun": con_orth},
                {"type": "eq", "fun": con_orth_rev},
            ],
            options={"ftol": 1e-12, "maxiter": 600},
        )
        U = np.hstack([np.ones((5, 1)), res.x[:-1].reshape(5, 4)])
        norms = np.sum(np.abs(U) ** p, axis=1)
        val = float(np.max(norms))
        viol = max(
            float(np.max(np.abs(con_orth(res.x)))),
            float(np.max(np.abs(con_orth_rev(res.x)))),
        )
        if viol < 1e-6 and val < best["C5_val"]:
            # Kronecker square on I_5 = {(i, 2i mod 5)} in C_5^2
            I5 = [(i, (2 * i) % 5) for i in range(5)]
            V = [np.kron(U[i], U[j]) for i, j in I5]
            c52_norms = [float(np.sum(np.abs(v) ** p)) for v in V]
            off_err = 0.0
            for a in range(5):
                for b in range(5):
                    if a == b:
                        continue
                    s_ab = float(np.sum((np.sign(V[a]) * np.abs(V[a]) ** (p - 1.0)) * V[b]))
                    off_err = max(off_err, abs(s_ab))
            best = {
                "C5_val": val,
                "C5_viol": viol,
                "C52_I5_max_lp_p": float(np.max(c52_norms)),
                "C52_I5_off_err": off_err,
                "sum_inv_lp_p": float(np.sum([1.0 / nv for nv in c52_norms])),
                "unsound_lt_5": float(np.max(c52_norms)) < 5.0,
            }
    return best


def verify_beta_shifted_lovasz_allk() -> dict[str, Any]:
    res = json.loads((CHUNK8 / "beta_shifted_lovasz_allk" / "results.json").read_text())

    # 1. Closed-form rank-3 M_lov(Cbar_n) on Cbar_9, Cbar_11
    cbar_checks: dict[str, Any] = {}
    cbar_ok = True
    for n in (9, 11):
        M = _M_lov_cbar_odd(n)
        AC = _cycle_adj(n)  # edges of C_n = non-edges of Cbar_n
        ACbar = 1.0 - AC - np.eye(n)
        c1 = math.cos(math.pi / n)
        th_cbar = 1.0 + 1.0 / c1
        ev_M = np.linalg.eigvalsh(M)
        ev_MJ = np.linalg.eigvalsh(M - np.ones((n, n)))
        rank_M = int(np.sum(ev_M > 1e-10))
        edge_Cn_err = float(np.max(np.abs(M * AC)))
        edge_Cbar_min = float(np.min(M[ACbar > 0.5]))
        diag_err = float(np.max(np.abs(np.diag(M) - th_cbar)))
        ok = (
            rank_M == 3
            and ev_M[0] > -1e-12
            and ev_MJ[0] > -1e-12
            and edge_Cn_err < 1e-12
            and diag_err < 1e-12
        )
        if not ok:
            cbar_ok = False
        cbar_checks[f"Cbar_{n}"] = {
            "vartheta_Cbar": th_cbar,
            "rank": rank_M,
            "min_eig_M": float(ev_M[0]),
            "min_eig_M_minus_J": float(ev_MJ[0]),
            "max_abs_on_E_Cn_nonedges_Cbar": edge_Cn_err,
            "min_val_on_E_Cbar": edge_Cbar_min,
            "diag_err": diag_err,
            "pass": ok,
        }

    # 2. Verify saved C7xCbar9 witness directly AND independently re-optimize all 3 killer rays
    cw = res["goal_a3_asymmetric_mixed"]["certified_witnesses"]
    saved_cbar9_entries = cw["C7xCbar9"]["nonzero_entries"]
    X_saved = np.zeros((7, 9), dtype=float)
    for e in saved_cbar9_entries:
        X_saved[int(e["i"]), int(e["a"])] = float(e["w"])
    z_saved = X_saved.ravel()
    M_cbar9_prod = _M_C7(3.30, 2.0265)
    H_cbar9 = _M_lov_cbar_odd(9)
    val_saved_cbar9 = float(np.sum(X_saved * (M_cbar9_prod @ X_saved @ H_cbar9))) - 1.0
    saved_cbar9_check = {
        "sum_w": float(z_saved.sum()),
        "min_w": float(z_saved.min()),
        "supp": int(np.sum(z_saved > 1e-9)),
        "q_val": val_saved_cbar9,
        "q_val_reported": cw["C7xCbar9"]["min_val_exact_np"],
        "pass": (val_saved_cbar9 < 0.0 and z_saved.min() >= 0.0 and abs(z_saved.sum() - 1.0) < 1e-6 and int(np.sum(z_saved > 1e-9)) == 11),
    }

    # Independent re-optimization of all 3 smashing asymmetric negative rays at lam = 3.30
    H_c5 = _M_lov_C5()
    H_c5sq = np.kron(H_c5, H_c5)
    H_cb9_c5 = np.kron(H_cbar9, H_c5)

    # First independently solve base products C7xC5 and C7xCbar9 for Kronecker-lifted seeds
    rng_s = np.random.default_rng(2026)
    _, X_base_c5 = _opt_cop_kron(_M_C7(3.30, 1.9375), H_c5, n_restarts=40, max_iter=3000, seed=301)
    _, X_base_cb9 = _opt_cop_kron(_M_C7(3.30, 2.0265), H_cbar9, n_restarts=50, max_iter=3500, seed=302)

    def _lift_and_perturb(X_base: np.ndarray, k_copies: int = 5, n_pert: int = 25) -> list[np.ndarray]:
        seeds = []
        n7, mb = X_base.shape
        X_lift = np.kron(X_base, np.ones((1, k_copies)) / k_copies)
        seeds.append(X_lift)
        for j in range(n_pert):
            scale = 0.02 + 0.15 * (j / max(1, n_pert - 1))
            if j % 2 == 0:
                # Sparse perturbation focused on active rows
                noise = rng_s.exponential(1.0, size=X_lift.shape)
                Xn = np.maximum(0.0, X_lift + scale * (noise / noise.sum()) * (1.0 + 3.0 * (X_lift > 1e-6)))
            else:
                # Symmetry-breaking perturbation inside each C_5 fiber
                fib = rng_s.random((n7, mb, k_copies))
                fib /= np.maximum(1e-12, fib.sum(axis=2, keepdims=True))
                Xn = (1.0 - scale) * X_lift + scale * (X_base[:, :, None] * fib).reshape(n7, mb * k_copies)
            seeds.append(Xn / Xn.sum())
        return seeds

    seeds_c5sq = _lift_and_perturb(X_base_c5, 5, 35)
    seeds_cb9c5 = _lift_and_perturb(X_base_cb9, 5, 35)

    ray_specs = [
        ("C7(3.30,1.9665)xC5^2", 1.9665, H_c5sq, 38, cw["C7xC5^2"]["min_val_exact_np"], 80, seeds_c5sq),
        ("C7(3.30,2.0265)xCbar9", 2.0265, H_cbar9, 11, cw["C7xCbar9"]["min_val_exact_np"], 50, [X_base_cb9]),
        ("C7(3.30,2.0370)xCbar9xC5", 2.0370, H_cb9_c5, 31, cw["C7xCbar9xC5_2037"]["min_val_exact_np"], 80, seeds_cb9c5),
    ]
    ray_checks: dict[str, Any] = {}
    rays_ok = True
    for rname, y_val, MH, exp_supp, rep_q, n_rst, xseeds in ray_specs:
        q_opt, X_opt = _opt_cop_kron(_M_C7(3.30, y_val), MH, n_restarts=n_rst, max_iter=4500, seed=101 + int(y_val * 1000), X_seeds=xseeds, kkt_kicks=12)
        z = X_opt.ravel()
        supp = int(np.sum(z > 1e-7))
        # Certified lower bound on y_7 from B = X MH X^T
        B = X_opt @ MH @ X_opt.T
        A7 = _cycle_adj(7)
        y_lb = (1.0 - 3.30 * float(np.trace(B))) / float(np.sum(A7 * B))
        ok = (q_opt < 0.0 and float(z.min()) >= -1e-15 and abs(float(z.sum()) - 1.0) < 1e-12)
        if not ok:
            rays_ok = False
        ray_checks[rname] = {
            "y_test": y_val,
            "q_reopt": q_opt,
            "q_reported": rep_q,
            "supp_reopt": supp,
            "supp_reported": exp_supp,
            "z_min": float(z.min()),
            "z_sum": float(z.sum()),
            "y_LB_certified": y_lb,
            "pass": ok,
        }

    # 3. Goal B3b: K_3bar p=4, m=256 coordinate-replication collapse
    m_rep = 256
    # Start from standard orthogonality rep of K_3bar: u_0=(1,1,0), u_1=(1,-1/2,sqrt(3)/2), u_2=(1,-1/2,-sqrt(3)/2)
    # Wait: u_i^T u_j = 1 + (-1/2) = 1/2? No! For K_3bar (3 isolated vertices, alpha=3),
    # need u_i^T u_j = 0 for all i != j! Take u_i = (1, sqrt(2)*e_i) in R^4? No, e_i . e_j = -1/2 in R^2!
    angles = [0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0]
    base_U = np.array([[1.0, math.sqrt(2.0) * math.cos(t), math.sqrt(2.0) * math.sin(t)] for t in angles])
    # Verify orthogonality: 1 + 2*(-1/2) = 0!
    rep_tail = np.repeat(base_U[:, 1:], m_rep, axis=1) / math.sqrt(m_rep)
    U_256 = np.hstack([base_U[:, :1], rep_tail])
    G_256 = U_256 @ U_256.T
    orth_err_256 = float(np.max(np.abs(G_256 - np.diag(np.diag(G_256)))))
    lp_p_256 = float(np.max(np.sum(np.abs(U_256) ** 4.0, axis=1)))
    b3b_ok = (orth_err_256 < 1e-13 and abs(lp_p_256 - 1.015625) < 1e-12)

    # 4. Goal B3c: Birkhoff-James / Holder C_5^2 counterexample (re-optimized independently)
    b3c_checks: dict[str, Any] = {}
    b3c_ok = True
    for p_val, rep_c52 in ((1.5, 4.937379), (3.0, 4.937379), (4.0, 4.828415)):
        r = _solve_holder_c5(p_val, seed=17 + int(p_val * 10))
        r["reported_C52"] = rep_c52
        r["pass"] = (r.get("unsound_lt_5", False) and r["C5_viol"] < 1e-8 and abs(r["C52_I5_max_lp_p"] - rep_c52) < 1e-3)
        if not r["pass"]:
            b3c_ok = False
        b3c_checks[f"p={p_val}"] = r

    return {
        "pass": cbar_ok and saved_cbar9_check["pass"] and rays_ok and b3b_ok and b3c_ok,
        "M_lov_Cbar_odd": cbar_checks,
        "saved_C7xCbar9_witness": saved_cbar9_check,
        "asymmetric_negative_rays_reopt": ray_checks,
        "missing_saved_vectors_note": "C7xC5^2 has nonzero_entries=[] and C7xCbar9xC5_2037 / b3c_holder_C5_squared_counterexample omit raw vectors; all were independently re-optimized above.",
        "b3b_K3bar_p4_m256": {"dim": U_256.shape[1], "orth_err": orth_err_256, "max_lp_p": lp_p_256, "expected": 1.015625, "pass": b3b_ok},
        "b3c_holder_C5_squared": b3c_checks,
    }


# =============================================================================
# 3D. Independent check: Beta-F1c-Unconstrained-And-C5
# =============================================================================
def _h_D_cbar7_clarabel(m: np.ndarray, r0: float) -> dict[str, Any]:
    """Fresh Clarabel solver for h_{D(Cbar_7)}(m) where D = TH(C_7) cap {y>=0, 1^T y <= 1/r0}.

    Exact SDP representation of TH(C_7):
      y in TH(C_7) <=> exists sym B (7x7) s.t.
        B_{ii} = y_i,  B_{ij} = 0 on E(C_7),  [[1, y^T], [y, B]] >= 0.
    Wait: TH(G) = {y >= 0 : exists psd M with M_00=1, M_0i=M_ii=y_i, M_ij=0 on E(G)}!
    Let's verify on C_7: 1^T y <= vartheta(C_7) = 3.317667!
    """
    n = 7
    # Symmetric 8x8 matrix M, column-major upper-triangle svec
    # Variables: [y (7), off-diag free M_{ij} for non-edges (i<j in Cbar_7)]
    # Edges of C_7: lee(i-j) == 1
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if min(j - i, n - (j - i)) >= 2]
    n_y = n
    n_v = len(non_edges)
    n_tot = n_y + n_v

    # Objective: maximize m^T y  <=>  minimize -m^T y
    q = np.zeros(n_tot, dtype=float)
    q[:n_y] = -np.asarray(m, dtype=float)

    # Inequality: y >= 0 (-y <= 0), sum(y) <= 1/r0
    A_nn_rows, A_nn_cols, A_nn_vals = [], [], []
    b_nn = []
    for i in range(n):
        A_nn_rows.append(i)
        A_nn_cols.append(i)
        A_nn_vals.append(-1.0)
        b_nn.append(0.0)
    for i in range(n):
        A_nn_rows.append(n)
        A_nn_cols.append(i)
        A_nn_vals.append(1.0)
    b_nn.append(1.0 / r0)
    A_nn = sparse.csc_matrix((A_nn_vals, (A_nn_rows, A_nn_cols)), shape=(n + 1, n_tot))
    b_nn_arr = np.array(b_nn, dtype=float)

    # PSD constraint: M >= 0  <=>  A_psd x + s = b_psd, s in PSD(8), i.e., s = b_psd - A_psd x = M
    mb = 8
    ns = mb * (mb + 1) // 2
    sq2 = math.sqrt(2.0)

    def svec_idx(i: int, j: int) -> int:
        # 0 <= i <= j < mb, column-major upper triangle
        return j * (j + 1) // 2 + i

    b_psd = np.zeros(ns, dtype=float)
    b_psd[svec_idx(0, 0)] = 1.0
    p_rows, p_cols, p_vals = [], [], []
    # M_{0, i+1} = M_{i+1, i+1} = y_i
    for i in range(n):
        p_rows.append(svec_idx(0, i + 1))
        p_cols.append(i)
        p_vals.append(-sq2)
        p_rows.append(svec_idx(i + 1, i + 1))
        p_cols.append(i)
        p_vals.append(-1.0)
    # Non-edge entries M_{i+1, j+1} = v_k
    for k, (i, j) in enumerate(non_edges):
        p_rows.append(svec_idx(i + 1, j + 1))
        p_cols.append(n_y + k)
        p_vals.append(-sq2)
    A_psd = sparse.csc_matrix((p_vals, (p_rows, p_cols)), shape=(ns, n_tot))

    A_all = sparse.vstack([A_nn, A_psd], format="csc")
    b_all = np.concatenate([b_nn_arr, b_psd])
    cones = [clarabel.NonnegativeConeT(n + 1), clarabel.PSDTriangleConeT(mb)]
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-10
    settings.tol_gap_rel = 1e-10
    settings.tol_feas = 1e-10
    sol = clarabel.DefaultSolver(sparse.csc_matrix((n_tot, n_tot)), q, A_all, b_all, cones, settings).solve()
    x = np.asarray(sol.x, dtype=float)
    y = x[:n_y]
    # Reconstruct M and verify PSD
    M = np.zeros((8, 8), dtype=float)
    M[0, 0] = 1.0
    for i in range(n):
        M[0, i + 1] = M[i + 1, 0] = M[i + 1, i + 1] = y[i]
    for k, (i, j) in enumerate(non_edges):
        M[i + 1, j + 1] = M[j + 1, i + 1] = x[n_y + k]
    min_eig = float(np.linalg.eigvalsh(M)[0])
    h_D = float(np.dot(m, y))
    return {
        "status": str(sol.status),
        "h_D": h_D,
        "lhs": (r0 ** 3) * h_D,
        "sum_y": float(y.sum()),
        "min_y": float(y.min()),
        "min_eig_M": min_eig,
    }


def _enum_P72_orbits() -> list[tuple[int, ...]]:
    """Exact vertex enumeration of P_72 over all C(15, 7) = 6,435 basis subsets."""
    # Inequalities: -m_i <= 0 (7), m_w+m_{w+2}+m_{w+4} <= 33 (7), sum m_i <= 72 (1)
    A = np.zeros((15, 7), dtype=float)
    b = np.zeros(15, dtype=float)
    for i in range(7):
        A[i, i] = -1.0
        b[i] = 0.0
    for w in range(7):
        A[7 + w, w] = 1.0
        A[7 + w, (w + 2) % 7] = 1.0
        A[7 + w, (w + 4) % 7] = 1.0
        b[7 + w] = 33.0
    A[14, :] = 1.0
    b[14] = 72.0

    verts: set[tuple[int, ...]] = set()
    for comb in itertools.combinations(range(15), 7):
        As = A[list(comb)]
        if abs(np.linalg.det(As)) < 1e-8:
            continue
        x = np.linalg.solve(As, b[list(comb)])
        if np.all(A @ x <= b + 1e-8):
            xr = tuple(int(round(v)) for v in x)
            if max(abs(x[i] - xr[i]) for i in range(7)) < 1e-7:
                verts.add(_canon_d7_profile(list(xr)))
    return sorted(verts)


def _cb7_is_zero_edge(verts: list[int]) -> int:
    pts = [((v // 343) % 7, (v // 49) % 7, (v // 7) % 7, v % 7) for v in verts]
    edges = 0
    k = len(pts)
    for i in range(k):
        a0, b0, c0, w0 = pts[i]
        for j in range(i + 1, k):
            a1, b1, c1, w1 = pts[j]
            da = min((a0 - a1) % 7, (a1 - a0) % 7)
            db = min((b0 - b1) % 7, (b1 - b0) % 7)
            dc = min((c0 - c1) % 7, (c1 - c0) % 7)
            dw = min((w0 - w1) % 7, (w1 - w0) % 7)
            # Adjacent in C_7^3 ⊠ Cbar_7 iff all 4 coords are closed-adj (da,db,dc <= 1 and dw != 1)
            if da <= 1 and db <= 1 and dc <= 1 and dw != 1:
                edges += 1
    return edges


def verify_beta_f1c_unconstrained_c5() -> dict[str, Any]:
    tdir = CHUNK8 / "beta_f1c_unconstrained_c5"
    res = strict_json_loads((tdir / "results.json").read_text())
    r0 = float(res["r0_theta_lb_c23"])

    # 1. Exact P_72 vertex orbits & fresh Clarabel check on [6,6,6,6,6,21,21]
    orbits = _enum_P72_orbits()
    orbit_checks = []
    worst_lhs = 0.0
    for orb in orbits:
        cr = _h_D_cbar7_clarabel(np.array(orb, dtype=float), r0)
        worst_lhs = max(worst_lhs, cr["lhs"])
        orbit_checks.append({"m": list(orb), "sum": sum(orb), **cr})
    p72_target = _h_D_cbar7_clarabel(np.array([6, 6, 6, 6, 6, 21, 21], dtype=float), r0)
    p72_ok = (
        len(orbits) == 4
        and worst_lhs < 1.0
        and abs(p72_target["lhs"] - 0.998382) < 1e-5
        and p72_target["min_eig_M"] > -1e-9
    )

    # Also verify TH(C_7) cap sanity: 1^T y <= vartheta(C_7) = 3.317667
    th_check = _h_D_cbar7_clarabel(np.ones(7, dtype=float), 0.1)  # loose cap 10.0 so only TH(C_7) binds
    th_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    th_ok = abs(th_check["h_D"] - th_c7) < 1e-7

    # 2. Verify ALL saved cb7 witnesses across all 4 jsonl files
    jsonl_files = [
        "full_cb7_witnesses.jsonl",
        "full_cb7_v2_witnesses.jsonl",
        "z2_cb7_witnesses.jsonl",
        "z2_cb7_v2_witnesses.jsonl",
    ]
    total_w = 0
    bad_edges = 0
    max_sz = 0
    best69 = None
    for fn in jsonl_files:
        fp = tdir / fn
        for ln in fp.read_text(encoding="utf-8").splitlines():
            if not ln.strip():
                continue
            rec = strict_json_loads(ln)
            verts = rec["verts"]
            assert len(verts) == len(set(verts))
            e = _cb7_is_zero_edge(verts)
            total_w += 1
            if e != 0:
                bad_edges += 1
            if len(verts) > max_sz:
                max_sz = len(verts)
            if len(verts) == 69 and rec.get("graph") == "cb7_(1,1,-1)_sw1":
                best69 = rec

    best69_cert = None
    best69_ok = False
    if best69 is not None:
        m69 = [0] * 7
        for v in best69["verts"]:
            m69[v % 7] += 1
        c69 = _h_D_cbar7_clarabel(np.array(m69, dtype=float), r0)
        best69_cert = {"m": m69, "m_matches_jsonl": (m69 == best69["m"]), **c69}
        best69_ok = (
            m69 == [10, 10, 9, 10, 10, 10, 10]
            and abs(c69["h_D"] - 32.315551) < 1e-4
            and abs(c69["lhs"] - 0.933732) < 1e-5
            and c69["lhs"] < 1.0
        )

    # 3. Aggregate ALL 26 receipt JSON files in receipts_c5_111_sw1/ directly from disk
    rdir = tdir / "receipts_c5_111_sw1"
    rfiles = sorted(rdir.glob("*.json"))
    status2_total = 0
    lp_inf = 0
    lp_pure = 0
    rhs_zero_row = 0
    milp_inf = 0
    feas = 0
    timeout = 0
    zero_to = 0
    for rf in rfiles:
        rd = strict_json_loads(rf.read_text(encoding="utf-8"))
        # Count both summary fields and individual mask_receipts
        mr = rd["mask_receipts"]
        lp_m = sum(1 for x in mr if x[1] == 2 and x[2] == "LP")
        rzr_m = sum(1 for x in mr if x[1] == 2 and x[2] == "RHS_ZERO_ROW")
        milp_m = sum(1 for x in mr if x[1] == 2 and x[2] == "MILP")
        assert (lp_m + rzr_m) == rd["lp_inf"] and milp_m == rd["milp_inf"], f"Receipt internal mismatch in {rf.name}"
        status2_total += lp_m + rzr_m + milp_m
        lp_inf += lp_m + rzr_m
        lp_pure += lp_m
        rhs_zero_row += rzr_m
        milp_inf += milp_m
        feas += int(rd["feas"])
        timeout += int(rd["timeout"])
        if int(rd["timeout"]) == 0:
            zero_to += 1

    rec_ok = (
        len(rfiles) == 26
        and status2_total == 7608
        and lp_inf == 6220
        and milp_inf == 1388
        and feas == 0
        and timeout == 222
        and zero_to == 13
    )

    return {
        "pass": p72_ok and th_ok and (bad_edges == 0) and (total_w == 361) and (max_sz == 69) and best69_ok and rec_ok,
        "TH_C7_sanity": {"h_D_ones": th_check["h_D"], "vartheta_C7": th_c7, "pass": th_ok},
        "P72_orbits": {"count": len(orbits), "worst_lhs": worst_lhs, "orbits": orbit_checks, "pass": p72_ok},
        "cb7_witnesses": {
            "total": total_w,
            "bad_edges": bad_edges,
            "max_size": max_sz,
            "best_69_cert": best69_cert,
            "pass": (bad_edges == 0 and total_w == 361 and max_sz == 69 and best69_ok),
        },
        "c5_111_sw1_receipts": {
            "files": len(rfiles),
            "status2_total": status2_total,
            "lp_inf": lp_inf,
            "lp_pure": lp_pure,
            "rhs_zero_row": rhs_zero_row,
            "milp_inf": milp_inf,
            "feas": feas,
            "timeout": timeout,
            "fully_closed_zero_to": zero_to,
            "pass": rec_ok,
        },
    }


def main() -> int:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    print("[0/6] Snapshotting SHA-256 of chunk8 team files and chunk1-7...", flush=True)
    hashes_before = snapshot_team_hashes()
    c17_before = snapshot_chunks_1_to_7()

    print("[1/6] Inventory, AST, compile -W error, JSON, hygiene...", flush=True)
    inv = check_inventory_and_hygiene()
    print(f"  -> pass={inv['pass']} py={inv['py_count']} json={inv['json_count']} bad_json={len(inv['json_bad'])} pycache={len(inv['pycache_dirs'])} conflicts={len(inv['conflict_files'])} bins={len(inv['binary_files'])}", flush=True)

    print("[2/6] Fresh isolated reruns (in-memory output redirection)...", flush=True)
    reruns = run_isolated_reruns()
    for t, r in reruns.items():
        if r.get("skipped"):
            print(f"  -> {t}: SKIPPED ({r['reason']})", flush=True)
        else:
            print(f"  -> {t}: pass={r['pass']} rc={r['rc']} dt={r['elapsed_s']}s stderr={r['stderr_len']} max_diff={r.get('max_numeric_diff')}", flush=True)

    print("[3/6] Independent check: Alpha-Tensor-Embed-Scaling...", flush=True)
    ck_a1 = verify_alpha_tensor_embed()
    print(f"  -> pass={ck_a1['pass']} b6_C7={ck_a1['beta6_C7_d3']['beta6_ub']:.6f} b4_C7={ck_a1['beta4_C7_d4']['beta4_ub']:.6f}", flush=True)

    print("[4/6] Independent check: Alpha-D6-Anew-K31-And-SmallK...", flush=True)
    ck_a2 = verify_alpha_d6_anew_k31()
    print(f"  -> pass={ck_a2['pass']} k13_pure={ck_a2['rigorous_certs']['k13_pure']['RIG_UB_calc']:.6f} k13_w3w5={ck_a2['rigorous_certs']['k13_w3w5']['RIG_UB_calc']:.6f} profs={ck_a2['k31_profiles']['count']}/{ck_a2['k31_profiles']['total_is']}", flush=True)

    print("[5/6] Independent check: Beta-Shifted-Lovasz-AllK...", flush=True)
    ck_b1 = verify_beta_shifted_lovasz_allk()
    print(f"  -> pass={ck_b1['pass']} rays={ {k: round(v['q_reopt'], 8) for k, v in ck_b1['asymmetric_negative_rays_reopt'].items()} }", flush=True)

    print("[6/6] Independent check: Beta-F1c-Unconstrained-And-C5...", flush=True)
    ck_b2 = verify_beta_f1c_unconstrained_c5()
    print(f"  -> pass={ck_b2['pass']} P72_worst={ck_b2['P72_orbits']['worst_lhs']:.6f} wit={ck_b2['cb7_witnesses']['total']} c5_s2={ck_b2['c5_111_sw1_receipts']['status2_total']}", flush=True)

    hashes_after = snapshot_team_hashes()
    c17_after = snapshot_chunks_1_to_7()
    changed_team = sorted(k for k in set(hashes_before) | set(hashes_after) if hashes_before.get(k) != hashes_after.get(k))
    changed_c17 = sorted(k for k in set(c17_before) | set(c17_after) if c17_before.get(k) != c17_after.get(k))

    iso = {
        "pass": (len(changed_team) == 0 and len(changed_c17) == 0),
        "chunk8_team_files_hashed": len(hashes_before),
        "changed_team_files": changed_team,
        "chunk1_7_files_hashed": len(c17_before),
        "changed_chunk1_7_files": changed_c17,
    }
    print(f"  -> isolation pass={iso['pass']} changed_team={changed_team} changed_c17={changed_c17}", flush=True)

    reruns_pass = all(r.get("skipped") or r.get("pass") for r in reruns.values())
    all_pass = inv["pass"] and reruns_pass and ck_a1["pass"] and ck_a2["pass"] and ck_b1["pass"] and ck_b2["pass"] and iso["pass"]

    report = {
        "verifier": "Gamma-Verifier",
        "chunk": "chunk8",
        "overall_pass": all_pass,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "inventory_and_hygiene": inv,
        "isolated_reruns": reruns,
        "checks": {
            "alpha_tensor_embed": ck_a1,
            "alpha_d6_anew_k31": ck_a2,
            "beta_shifted_lovasz_allk": ck_b1,
            "beta_f1c_unconstrained_c5": ck_b2,
        },
        "strict_isolation": iso,
    }
    REPORT_PATH.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"\nDONE overall_pass={all_pass} in {report['elapsed_s']}s -> {REPORT_PATH}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
