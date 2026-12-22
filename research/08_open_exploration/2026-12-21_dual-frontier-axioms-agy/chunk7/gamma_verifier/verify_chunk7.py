#!/usr/bin/env python3
"""Team Gamma-Verifier — Independent Zero-Shared-Code Verifier for Chunk 7.

Writes ONLY inside chunk7/gamma_verifier/.
NEVER imports from any team script or prior chunk script.
Run as:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_chunk7.py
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
from decimal import Decimal, getcontext
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp, minimize
from scipy.sparse import lil_matrix

getcontext().prec = 80

GAMMA_DIR = Path(__file__).resolve().parent
CHUNK7_DIR = GAMMA_DIR.parent
PROGRAM_DIR = CHUNK7_DIR.parent
PYTHON_BIN = "/opt/homebrew/opt/python@3.15/bin/python3"
REPORT_PATH = GAMMA_DIR / "gamma_chunk7_report.json"

TEAM_DIRS = [
    "alpha_kill_q3",
    "alpha_d6_anew_bnb",
    "beta_shifted_lovasz",
    "beta_f1c_k4_final5",
]

BINARY_MAGICS = (
    b"\x7fELF",
    b"\xfe\xed\xfa\xce",
    b"\xce\xfa\xed\xfe",
    b"\xfe\xed\xfa\xcf",
    b"\xcf\xfa\xed\xfe",
    b"\xca\xfe\xba\xbe",
)

CLARABEL_OPTS = {
    "tol_gap_abs": 1e-7,
    "tol_gap_rel": 1e-7,
    "tol_feas": 1e-7,
    "max_iter": 1000,
    "equilibrate_enable": True,
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def snapshot_tree(root: Path, exclude_subdir: str | None = None) -> dict[str, str]:
    snap: dict[str, str] = {}
    if not root.exists():
        return snap
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root)
        if exclude_subdir and rel.parts and rel.parts[0] == exclude_subdir:
            continue
        snap[str(rel)] = sha256_file(p)
    return snap


def snapshot_prev_chunks() -> dict[str, dict[str, Any]]:
    snap: dict[str, dict[str, Any]] = {}
    for k in range(1, 7):
        cdir = PROGRAM_DIR / f"chunk{k}"
        if not cdir.exists():
            continue
        for p in sorted(cdir.rglob("*")):
            if p.is_file():
                st = p.stat()
                rel = f"chunk{k}/{p.relative_to(cdir)}"
                snap[rel] = {"size": st.st_size, "mtime_ns": st.st_mtime_ns}
    return snap


def check_json_finite(obj: Any, path: str = "$") -> list[str]:
    bad: list[str] = []
    if isinstance(obj, float):
        if not math.isfinite(obj):
            bad.append(f"{path}={obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            bad.extend(check_json_finite(v, f"{path}.{k}"))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            bad.extend(check_json_finite(v, f"{path}[{i}]"))
    return bad


# =============================================================================
# 1. Inventory, AST, compile -W error, JSON/NPZ, Hygiene
# =============================================================================

def audit_inventory_and_hygiene() -> dict[str, Any]:
    py_files: list[Path] = []
    json_files: list[Path] = []
    npz_files: list[Path] = []
    pycache_dirs: list[str] = []
    icloud_conflicts: list[str] = []
    binaries: list[str] = []
    conflict_re = re.compile(r" \d+\.[^/]+$")

    for root, dirs, files in os.walk(CHUNK7_DIR):
        root_p = Path(root)
        if root_p == GAMMA_DIR or GAMMA_DIR in root_p.parents:
            continue
        for d in dirs:
            if d == "__pycache__":
                pycache_dirs.append(str((root_p / d).relative_to(CHUNK7_DIR)))
        for fn in files:
            p = root_p / fn
            rel = str(p.relative_to(CHUNK7_DIR))
            if conflict_re.search(fn):
                icloud_conflicts.append(rel)
            with p.open("rb") as f:
                head = f.read(4)
            if head in BINARY_MAGICS:
                binaries.append(rel)
            if p.suffix == ".py":
                py_files.append(p)
            elif p.suffix == ".json":
                json_files.append(p)
            elif p.suffix == ".npz":
                npz_files.append(p)

    py_checks: list[dict[str, Any]] = []
    forbidden_hits: list[dict[str, Any]] = []

    for p in sorted(py_files):
        rel = str(p.relative_to(CHUNK7_DIR))
        src = p.read_text(encoding="utf-8")
        ast_ok = False
        compile_ok = False
        err = None
        try:
            tree = ast.parse(src, filename=str(p))
            ast_ok = True
            compile(tree, filename=str(p), mode="exec")
            compile_ok = True
        except Exception as e:
            err = f"{type(e).__name__}: {e}"

        # Static scans for forbidden patterns
        hits_here: list[str] = []
        for lineno, line in enumerate(src.splitlines(), 1):
            low = line.lower()
            if "cuda" in low and 'cuda_visible_devices=""' not in low and "cuda_visible_devices" not in low:
                hits_here.append(f"L{lineno}:cuda:{line.strip()[:100]}")
            if re.search(r"^\s*except\s*:", line):
                hits_here.append(f"L{lineno}:bare_except:{line.strip()[:100]}")
            if re.search(r"\.parents\[\s*[2-9]\s*\]", line) and any(tok in line for tok in ("write_text", "write_bytes", "open(")):
                hits_here.append(f"L{lineno}:parent_write_candidate:{line.strip()[:100]}")
        # AST check for silent except ...: pass
        if ast_ok:
            for node in ast.walk(tree):
                if isinstance(node, ast.ExceptHandler):
                    if node.type is None:
                        hits_here.append(f"L{node.lineno}:ast_bare_except")
                    if len(node.body) == 1 and isinstance(node.body[0], ast.Pass):
                        hits_here.append(f"L{node.lineno}:ast_silent_except_pass")
        if hits_here:
            forbidden_hits.append({"file": rel, "hits": hits_here})

        py_checks.append({
            "file": rel,
            "ast_ok": ast_ok,
            "compile_ok": compile_ok,
            "error": err,
        })

    json_checks: list[dict[str, Any]] = []
    for p in sorted(json_files):
        rel = str(p.relative_to(CHUNK7_DIR))
        ok = False
        bad_nums: list[str] = []
        err = None
        try:
            def reject_const(c: str) -> Any:
                raise ValueError(f"Non-standard JSON constant: {c}")
            obj = json.loads(p.read_text(encoding="utf-8"), parse_constant=reject_const)
            bad_nums = check_json_finite(obj)
            ok = len(bad_nums) == 0
        except Exception as e:
            err = f"{type(e).__name__}: {e}"
        json_checks.append({"file": rel, "ok": ok, "nonfinite": bad_nums, "error": err})

    npz_checks: list[dict[str, Any]] = []
    for p in sorted(npz_files):
        rel = str(p.relative_to(CHUNK7_DIR))
        ok = False
        info: dict[str, Any] = {}
        err = None
        try:
            with np.load(p, allow_pickle=False) as d:
                bad_cnt = 0
                keys_info = {}
                for k in d.files:
                    arr = d[k]
                    nf = int(np.size(arr) - np.isfinite(arr).sum()) if np.issubdtype(arr.dtype, np.number) else 0
                    bad_cnt += nf
                    keys_info[k] = {"shape": list(arr.shape), "dtype": str(arr.dtype), "nonfinite": nf}
                info = keys_info
                ok = bad_cnt == 0
        except Exception as e:
            err = f"{type(e).__name__}: {e}"
        npz_checks.append({"file": rel, "ok": ok, "keys": info, "error": err})

    passed = (
        all(c["ast_ok"] and c["compile_ok"] for c in py_checks)
        and all(c["ok"] for c in json_checks)
        and all(c["ok"] for c in npz_checks)
        and len(pycache_dirs) == 0
        and len(icloud_conflicts) == 0
        and len(binaries) == 0
    )
    return {
        "pass": passed,
        "counts": {
            "py_files": len(py_files),
            "json_files": len(json_files),
            "npz_files": len(npz_files),
            "pycache_dirs": len(pycache_dirs),
            "icloud_conflicts": len(icloud_conflicts),
            "binaries": len(binaries),
            "forbidden_pattern_files": len(forbidden_hits),
        },
        "pycache_dirs": pycache_dirs,
        "icloud_conflicts": icloud_conflicts,
        "binaries": binaries,
        "py_checks": py_checks,
        "forbidden_hits": forbidden_hits,
        "json_checks": json_checks,
        "npz_checks": npz_checks,
    }


# =============================================================================
# 2. Fresh Isolated Reruns (in-memory output redirect, SHA-256 untouched)
# =============================================================================

def compare_json_fields(
    a: Any, b: Any, path: str = "$", ignore_keys: set[str] | None = None, rtol: float = 1e-6, atol: float = 1e-8
) -> list[str]:
    ignore_keys = ignore_keys or set()
    diffs: list[str] = []
    if type(a) is not type(b):
        if isinstance(a, (int, float)) and isinstance(b, (int, float)):
            if not math.isclose(float(a), float(b), rel_tol=rtol, abs_tol=atol):
                diffs.append(f"{path}: saved={a} vs rerun={b}")
        else:
            diffs.append(f"{path}: type {type(a).__name__} vs {type(b).__name__}")
        return diffs
    if isinstance(a, dict):
        keys_a, keys_b = set(a.keys()), set(b.keys())
        if keys_a != keys_b:
            diffs.append(f"{path}: key mismatch only_saved={sorted(keys_a - keys_b)} only_rerun={sorted(keys_b - keys_a)}")
        for k in sorted(keys_a & keys_b):
            if k in ignore_keys:
                continue
            diffs.extend(compare_json_fields(a[k], b[k], f"{path}.{k}", ignore_keys, rtol, atol))
    elif isinstance(a, list):
        if len(a) != len(b):
            diffs.append(f"{path}: len {len(a)} vs {len(b)}")
            return diffs
        for i, (va, vb) in enumerate(zip(a, b)):
            diffs.extend(compare_json_fields(va, vb, f"{path}[{i}]", ignore_keys, rtol, atol))
    elif isinstance(a, float):
        if not math.isclose(a, b, rel_tol=rtol, abs_tol=atol):
            diffs.append(f"{path}: saved={a} vs rerun={b} (abs={abs(a-b):.3e})")
    else:
        if a != b:
            diffs.append(f"{path}: saved={a!r} vs rerun={b!r}")
    return diffs


def rerun_script_redirected(
    script_path: Path,
    replace_old: str,
    replace_new: str,
    tmp_out: Path,
    saved_json: Path,
    ignore_keys: set[str],
    rtol: float = 1e-6,
    atol: float = 1e-8,
) -> dict[str, Any]:
    if tmp_out.exists():
        tmp_out.unlink()
    wrapper = f"""
import sys
from pathlib import Path
script_path = Path({str(script_path)!r})
src = script_path.read_text(encoding="utf-8")
old = {replace_old!r}
new = {replace_new!r}
assert src.count(old) == 1, f"Expected 1 occurrence of {{old!r}}, found {{src.count(old)}}"
src = src.replace(old, new, 1)
sys.path.insert(0, str(script_path.parent))
ns = {{"__name__": "__main__", "__file__": str(script_path)}}
exec(compile(src, str(script_path), "exec"), ns)
"""
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    t0 = time.perf_counter()
    proc = subprocess.run(
        [PYTHON_BIN, "-B", "-W", "error", "-c", wrapper],
        cwd=str(script_path.parent),
        env=env,
        capture_output=True,
        text=True,
        timeout=180,
    )
    elapsed = time.perf_counter() - t0
    diffs: list[str] = []
    out_exists = tmp_out.exists()
    if proc.returncode == 0 and out_exists:
        saved = json.loads(saved_json.read_text(encoding="utf-8"))
        rerun = json.loads(tmp_out.read_text(encoding="utf-8"))
        diffs = compare_json_fields(saved, rerun, ignore_keys=ignore_keys, rtol=rtol, atol=atol)
    if tmp_out.exists():
        tmp_out.unlink()
    return {
        "script": str(script_path.relative_to(CHUNK7_DIR)),
        "rc": proc.returncode,
        "elapsed_sec": round(elapsed, 3),
        "stderr_len": len(proc.stderr),
        "stderr_preview": proc.stderr[:500] if proc.stderr else "",
        "output_written_to_tmp": out_exists,
        "n_diffs": len(diffs),
        "diffs_sample": diffs[:20],
        "pass": proc.returncode == 0 and len(proc.stderr) == 0 and out_exists and len(diffs) == 0,
    }


def run_isolated_reruns() -> dict[str, Any]:
    tmp_aq3 = GAMMA_DIR / "_tmp_rerun_alpha_kill_q3.json"
    tmp_bf1c = GAMMA_DIR / "_tmp_rerun_beta_f1c_k4_final5.json"

    r_aq3 = rerun_script_redirected(
        CHUNK7_DIR / "alpha_kill_q3/script.py",
        'OUT_JSON = HERE / "results.json"',
        f"OUT_JSON = Path({str(tmp_aq3)!r})",
        tmp_aq3,
        CHUNK7_DIR / "alpha_kill_q3/results.json",
        ignore_keys={"runtime_seconds"},
    )
    r_bf1c = rerun_script_redirected(
        CHUNK7_DIR / "beta_f1c_k4_final5/script.py",
        'out_path = OUT_DIR / "results.json"',
        f"out_path = Path({str(tmp_bf1c)!r})",
        tmp_bf1c,
        CHUNK7_DIR / "beta_f1c_k4_final5/results.json",
        ignore_keys={"verification_elapsed_sec"},
    )
    return {
        "pass": r_aq3["pass"] and r_bf1c["pass"],
        "alpha_kill_q3": r_aq3,
        "beta_f1c_k4_final5": r_bf1c,
    }


# =============================================================================
# 3A. Zero-Shared-Code Math Checks — Alpha-Kill-q3-Asymptotic
# =============================================================================

def verify_alpha_kill_q3() -> dict[str, Any]:
    def cycle_vals(n: int) -> dict[str, Any]:
        cc = math.cos(math.pi / n)
        th = n * cc / (1.0 + cc)
        a1 = th / n
        m = (n - 1) // 2
        s1 = np.array([(cc + math.cos(2.0 * math.pi * m * u / n)) / (1.0 + cc) for u in range(n)], dtype=float)
        s1[1] = s1[-1] = 0.0
        g1 = 1.0 - (s1 - np.eye(n)[0]) / a1
        c_val = 1.0 + 2.0 * cc - 1.0 / cc
        return {"n": n, "cc": cc, "th": th, "a1": a1, "g1": g1, "c": c_val, "b3": 1.0 / c_val, "b4": 1.0 / (c_val ** 2)}

    # 1. G_{N[0]} Tensor-Embedding Theorem eigenvalue check (n=5, n=7)
    gn0_results: dict[str, Any] = {}
    for n in (5, 7):
        p = cycle_vals(n)
        idx = [0, 1, n - 1]
        G = np.array([[p["g1"][(a - b) % n] for b in idx] for a in idx], dtype=float)
        e = np.array([2.0 * p["cc"], 1.0, 1.0], dtype=float)
        e /= np.linalg.norm(e)
        res = float(np.max(np.abs(G @ e - (1.0 / p["a1"]) * e)))
        gn0_results[f"C_{n}"] = {
            "G_N0": G.tolist(),
            "e": e.tolist(),
            "target_eig": 1.0 / p["a1"],
            "linf_residual": res,
            "pass": res < 1e-14,
        }

    # 2. Theorem 4A (Model B): Var(|I|)/mu_1^2 = -(1 - beta_k)(1 - vartheta^{-d})
    # Independently derive from F_1 = beta * T, F_2 = beta^2 * (T^2 - T) and q_m' = q_m / beta
    def model_b_check(n: int, beta: float, d_list: list[int]) -> dict[str, Any]:
        cc = Decimal(str(math.cos(math.pi / n)))
        # High-precision cos(pi/n) via Newton or float? Use float for th since checking to 1e-6, plus exact Decimal formula on float th.
        th = Decimal(str(cycle_vals(n)["th"]))
        b = Decimal(str(beta))
        rows = {}
        for d in d_list:
            T = th ** d
            F1_p = T
            F2_p = b * (T * T - T)
            var_over_mu1_sq = (F2_p + F1_p - F1_p * F1_p) / (F1_p * F1_p)
            closed_form = -(Decimal(1) - b) * (Decimal(1) - Decimal(1) / T)
            assert abs(var_over_mu1_sq - closed_form) < Decimal("1e-70")
            rows[str(d)] = float(var_over_mu1_sq)
        asym = float(-(Decimal(1) - b))
        return {"asymptotic_limit": asym, "by_d": rows}

    p5, p7 = cycle_vals(5), cycle_vals(7)
    mb_c7_q3 = model_b_check(7, p7["b3"], [1, 2, 5, 10, 30])
    mb_c7_q4 = model_b_check(7, p7["b4"], [1, 2, 5, 10, 30])
    mb_c5_q3 = model_b_check(5, p5["b3"], [1, 2, 5, 10, 30])

    # Verify against team's reported limits (-0.408991, -0.650708, -0.276393)
    mb_pass = (
        abs(mb_c7_q3["asymptotic_limit"] - (-0.408991)) < 1e-6
        and abs(mb_c7_q4["asymptotic_limit"] - (-0.650708)) < 1e-6
        and abs(mb_c5_q3["asymptotic_limit"] - (-0.276393)) < 1e-6
    )

    # 3. Theorem 4C: q_3_ext (m=4) negative eigenvalue on L(x_0 x_u) & exact lift to d+1
    def l_x0_xu_check(n: int, d0: int, u_nz: tuple[int, ...], beta: float) -> dict[str, Any]:
        p = cycle_vals(n)
        g1, a1 = p["g1"], p["a1"]
        pts = list(itertools.product(range(n), repeat=d0))
        A_set = [tuple([0] * d0), u_nz]
        # W = vertices non-adjacent to all vertices in A_set (and not in A_set)
        def is_non_closed_nbr(x: tuple[int, ...], y: tuple[int, ...]) -> bool:
            return any(min((x[j] - y[j]) % n, (y[j] - x[j]) % n) >= 2 for j in range(len(x)))

        W = [v for v in pts if all(is_non_closed_nbr(v, a) for a in A_set)]
        fv = np.array([
            math.prod(1.0 - math.prod(g1[(v[j] - a[j]) % n] for j in range(d0)) for a in A_set)
            for v in W
        ], dtype=float)
        GW = np.array([
            [math.prod(g1[(v[j] - w[j]) % n] for j in range(d0)) for w in W]
            for v in W
        ], dtype=float)
        # Normalized Schur matrix of L(x_A): Mat_{v,w} = delta_{v,w} fv_v - beta * a1^d0 * fv_v * fv_w * GW_{v,w}
        Mat0 = np.diag(fv) - beta * (a1 ** d0) * np.outer(fv, fv) * GW
        evals, evecs = np.linalg.eigh(0.5 * (Mat0 + Mat0.T))
        lam0 = float(evals[0])
        z = evecs[:, 0]

        # Lift to d1 = d0 + 1 on N[0] x W
        d1 = d0 + 1
        e = np.array([2.0 * p["cc"], 1.0, 1.0], dtype=float)
        e /= np.linalg.norm(e)
        N0 = [0, 1, n - 1]
        W_lift = [(a0,) + v for a0 in N0 for v in W]
        A_lift = [(0,) + a for a in A_set]
        fv_l = np.array([
            math.prod(1.0 - math.prod(g1[(v[j] - a[j]) % n] for j in range(d1)) for a in A_lift)
            for v in W_lift
        ], dtype=float)
        G_l = np.array([
            [math.prod(g1[(v[j] - w[j]) % n] for j in range(d1)) for w in W_lift]
            for v in W_lift
        ], dtype=float)
        Mat1 = np.diag(fv_l) - beta * (a1 ** d1) * np.outer(fv_l, fv_l) * G_l
        w_vec = np.kron(e, z)
        rq1 = float(w_vec @ Mat1 @ w_vec)
        return {
            "graph": f"C_{n}^{d0}->{d1}",
            "u_nz": list(u_nz),
            "W_size": len(W),
            "lam_min_d0": lam0,
            "lifted_rq_d1": rq1,
            "lift_diff": abs(lam0 - rq1),
            "pass": lam0 < 0.0 and abs(lam0 - rq1) < 1e-13,
        }

    lift_c5_2 = l_x0_xu_check(5, 2, (2, 2), p5["b3"])
    lift_c7_3 = l_x0_xu_check(7, 3, (0, 3, 3), p7["b3"])
    lift_pass = (
        lift_c5_2["pass"] and lift_c7_3["pass"]
        and abs(lift_c5_2["lam_min_d0"] - (-0.237993)) < 1e-5
        and abs(lift_c7_3["lam_min_d0"] - (-0.012029)) < 1e-5
    )

    # 4. Exact local realizability condition beta * alpha_1^d * c^(s-1) < 2^(1/s) - 1
    def d0_min(p: dict[str, Any], beta: float, s: int) -> int:
        rhs = (2.0 ** (1.0 / s)) - 1.0
        for d in range(1, 100):
            if beta * (p["a1"] ** d) * (p["c"] ** (s - 1)) < rhs:
                return d
        return -1

    d0_c7_q3 = {str(s): d0_min(p7, p7["b3"], s) for s in (3, 4, 5, 6, 8, 10)}
    d0_c5_q3 = {str(s): d0_min(p5, p5["b3"], s) for s in (3, 4, 5, 6, 8, 10)}
    d0_pass = (d0_c7_q3["3"] == 3 and d0_c7_q3["4"] == 4 and d0_c7_q3["10"] == 10)

    overall = all(v["pass"] for v in gn0_results.values()) and mb_pass and lift_pass and d0_pass
    return {
        "pass": overall,
        "G_N0_tensor_embedding": gn0_results,
        "model_B_theorem_4A": {
            "C7_q3": mb_c7_q3,
            "C7_q4": mb_c7_q4,
            "C5_q3": mb_c5_q3,
            "pass": mb_pass,
        },
        "theorem_4C_q3_ext_lifts": {
            "C5_2_to_3": lift_c5_2,
            "C7_3_to_4": lift_c7_3,
            "pass": lift_pass,
        },
        "local_realizability_d0": {
            "C7_q3": d0_c7_q3,
            "C5_q3": d0_c5_q3,
            "pass": d0_pass,
        },
    }


# =============================================================================
# 3B. Zero-Shared-Code Math Checks — Alpha-D6-Anew-Exact-BnB
# =============================================================================

def verify_alpha_d6_anew() -> dict[str, Any]:
    ad_dir = CHUNK7_DIR / "alpha_d6_anew_bnb"
    res = json.loads((ad_dir / "results.json").read_text(encoding="utf-8"))
    orbits = res["orbits"]
    a_pure = np.array([o["a_pure"] for o in orbits], dtype=float)
    a_w3w5 = np.array([o["a_w3w5"] for o in orbits], dtype=float)
    tau = float(res["tau_LP_min_d6_th"])

    # Independently build B_3 orbit map on Z_7^3
    coords = [
        (a, b, c)
        for a in range(4)
        for b in range(a, 4)
        for c in range(b, 4)
        if not (c <= 1 and (a, b, c) != (0, 0, 0))
    ]
    assert len(coords) == 17
    for i, (a, b, c) in enumerate(coords):
        assert orbits[i]["name"] == f"{a}{b}{c}"
    cmap: dict[tuple[int, int, int], int] = {}
    for i, (a, b, c) in enumerate(coords):
        for p in itertools.permutations((a, b, c)):
            for s0 in (1, -1):
                for s1 in (1, -1):
                    for s2 in (1, -1):
                        cmap[((s0 * p[0]) % 7, (s1 * p[1]) % 7, (s2 * p[2]) % 7)] = i

    # 1. Verify c7_3_pool_v5.npz
    with np.load(ad_dir / "c7_3_pool_v5.npz", allow_pickle=False) as d:
        assert d.files == ["samp"]
        pool = d["samp"]
    n_rows, n_cols = pool.shape
    all_finite = bool(np.all(np.isfinite(pool)))
    all_nonneg = bool(np.all(pool >= 0))
    n_unique = int(np.unique(pool, axis=0).shape[0])
    max_pure = float(np.max(pool @ a_pure))
    max_w3w5 = float(np.max(pool @ a_w3w5))
    pool_pass = (
        n_rows == 32199 and n_cols == 17 and all_finite and all_nonneg
        and n_unique == 32199 and max_pure <= 1e-12 and max_w3w5 <= 1e-12
    )

    # 2. Verify exact 343x343 Z_7^3-circulant matrix A eigenvalue spectrum
    pts = [(x, y, z) for x in range(7) for y in range(7) for z in range(7)]
    A = np.zeros((343, 343), dtype=float)
    for i, (x0, y0, z0) in enumerate(pts):
        for j, (x1, y1, z1) in enumerate(pts):
            diff = ((x1 - x0) % 7, (y1 - y0) % 7, (z1 - z0) % 7)
            oi = cmap.get(diff)
            if oi is not None:
                A[i, j] = a_pure[oi]
    A_sym_err = float(np.max(np.abs(A - A.T)))
    eigs = np.linalg.eigvalsh(A)
    n_pos = int(np.sum(eigs > 1e-12))
    n_neg = int(np.sum(eigs < -1e-12))
    sum_pos = float(np.sum(eigs[eigs > 1e-12]))
    eig_max = float(eigs[-1])
    eig_min = float(eigs[0])

    # Cross-check with 3D FFT to inspect positive frequency coordinates
    A0 = np.zeros((7, 7, 7), dtype=float)
    for diff, oi in cmap.items():
        A0[diff] = a_pure[oi]
    fft_eigs = np.real(np.fft.fftn(A0))
    fft_diff = float(np.max(np.abs(np.sort(fft_eigs.ravel()) - np.sort(eigs))))
    pos_freqs_with_2 = [
        [fx, fy, fz]
        for fx in range(7) for fy in range(7) for fz in range(7)
        if fft_eigs[fx, fy, fz] > 1e-12 and any(min(c, 7 - c) == 2 for c in (fx, fy, fz))
    ]
    spec_pass = (
        A_sym_err == 0.0 and fft_diff < 1e-12
        and n_pos == 73 and n_neg == 270
        and abs(sum_pos - 44.916118) < 1e-5
        and abs(eig_max - 2.698860) < 1e-5
        and abs(eig_min - (-3.887259)) < 1e-5
        and len(pos_freqs_with_2) == 0
    )

    # 3. Verify PSD-shifted B = A + W y bound (+8.179123)
    # Using exact B_3-averaged character kernel: for frequency orbit F,
    #   K_F(u) = (1/|F|) sum_{xi in F} cos(2 pi xi·u / 7).
    # Its 3D DFT is (343/|F|) on xi in F and 0 elsewhere, so the circulant matrix W_F is PSD!
    psd_info = res["upper_bound_hierarchy"]["psd_shift_B_ne_le_0"]
    y_list = psd_info["nonzero_y"]
    Wy0 = np.zeros((7, 7, 7), dtype=float)
    y_all_nonneg = True
    for item in y_list:
        f0, f1, f2 = item["freq_orb"]
        yv = float(item["y"])
        if yv < 0:
            y_all_nonneg = False
        f_orb: set[tuple[int, int, int]] = set()
        for p in itertools.permutations((f0, f1, f2)):
            for s0 in (1, -1):
                for s1 in (1, -1):
                    for s2 in (1, -1):
                        f_orb.add(((s0 * p[0]) % 7, (s1 * p[1]) % 7, (s2 * p[2]) % 7))
        Fhat = np.zeros((7, 7, 7), dtype=float)
        for fq in f_orb:
            Fhat[fq] = yv * (343.0 / len(f_orb))
        Wy0 += np.real(np.fft.ifftn(Fhat))
    B0_full = A0 + Wy0
    # Check eigenvalues of W_y are all >= 0 via FFT
    Wy_min_eig = float(np.min(np.real(np.fft.fftn(Wy0))))
    B_ne_vec = np.zeros(17, dtype=float)
    for o_i, (a, b, c) in enumerate(coords):
        B_ne_vec[o_i] = float(B0_full[a, b, c])
    max_B_offdiag = float(np.max(B_ne_vec[1:]))
    B0_diag = float(B_ne_vec[0])
    ub_33_B0 = 33.0 * B0_diag
    pool_max_B = float(np.max(pool @ B_ne_vec))
    saved_B_ne = np.array(psd_info["B_ne"], dtype=float)
    B_ne_diff = float(np.max(np.abs(B_ne_vec - saved_B_ne)))
    psd_pass = (
        y_all_nonneg and Wy_min_eig >= -1e-13 and max_B_offdiag <= 1e-12
        and abs(ub_33_B0 - 8.179123) < 1e-5
        and B_ne_diff < 1e-12
        and pool_max_B <= ub_33_B0 + 1e-9
        and abs(pool_max_B - float(psd_info["pool_max_B"])) < 1e-9
    )

    # 4. Independently verify k=33 and k=32 witnesses and receipt consistency
    def check_layer_wit(w: dict[str, Any]) -> dict[str, Any]:
        lays = w["layers_u64"]
        k = w["k"]
        wpts = [(x, b // 7, b % 7) for x, m in enumerate(lays) for b in range(49) if (m >> b) & 1]
        conflicts = 0
        cnt = [0] * 17
        cnt[0] = len(wpts)
        for i in range(len(wpts)):
            for j in range(i + 1, len(wpts)):
                dinf = max(min(abs(wpts[i][c] - wpts[j][c]), 7 - abs(wpts[i][c] - wpts[j][c])) for c in range(3))
                if dinf <= 1:
                    conflicts += 1
                else:
                    cnt[cmap[tuple((wpts[j][c] - wpts[i][c]) % 7 for c in range(3))]] += 2
        vp = float(np.dot(a_pure, cnt))
        vw = float(np.dot(a_w3w5, cnt))
        return {
            "k": len(wpts),
            "conflicts": conflicts,
            "counts_match": cnt == w["orbit_counts"],
            "val_pure": vp,
            "val_w3w5": vw,
            "in_pool_v5": bool(np.any(np.all(pool == np.array(cnt, dtype=np.int64), axis=1))),
            "pass": len(wpts) == k and conflicts == 0 and cnt == w["orbit_counts"]
                    and abs(vp - w["val_pure"]) < 1e-13 and abs(vw - w["val_w3w5"]) < 1e-13,
        }

    k33_info = res["exact_enumeration"]["k33"]
    k32_info = res["exact_enumeration"]["k32"]
    w33 = check_layer_wit(k33_info["witness"])
    w32 = check_layer_wit(k32_info["witness"])
    batches = k32_info["batches"]
    b_profs = sum(b["profiles"] for b in batches)
    b_is = sum(b["is_enumerated"] for b in batches)
    b_rt = sum(b["runtime_s"] for b in batches)
    k33_in_pool = int(np.sum(pool[:, 0] == 33))
    receipt_pass = (
        k33_info["profiles"] == 20 and k33_info["skipped_no_n10"] == 0
        and k33_info["is_enumerated"] == 4568 and k33_info["unique_orbit_vecs"] == 1013
        and k33_in_pool == 1013
        and abs(k33_info["exact_max_pure"] - (-0.103759)) < 1e-6
        and w33["pass"] and w33["in_pool_v5"] and w32["pass"] and w32["in_pool_v5"]
        and k32_info["profiles"] == 76 and b_profs == 76 and k32_info["skipped_no_n10"] == 0
        and k32_info["is_enumerated"] == 32908031 and b_is == 32908031
        and all(not b["found_ce"] for b in batches) and not k32_info["found_ce"]
        and abs(b_rt - k32_info["total_runtime_s"]) < 1e-3
        and all(r["pure_ub"] < tau and r["w3w5_ub"] < tau for r in res["d3_lp_by_k"] if r["k"] <= 12)
    )

    return {
        "pass": pool_pass and spec_pass and psd_pass and receipt_pass,
        "pool_v5": {
            "rows": n_rows, "cols": n_cols, "unique": n_unique,
            "all_finite": all_finite, "all_nonneg": all_nonneg,
            "max_pure": max_pure, "max_w3w5": max_w3w5, "k33_rows": k33_in_pool,
            "pass": pool_pass,
        },
        "spectrum_343": {
            "sym_err": A_sym_err, "fft_vs_eigh_diff": fft_diff,
            "n_pos": n_pos, "n_neg": n_neg, "sum_pos": sum_pos,
            "eig_max": eig_max, "eig_min": eig_min,
            "pos_freqs_containing_coord_2": pos_freqs_with_2,
            "pass": spec_pass,
        },
        "psd_shift_B": {
            "y_all_nonneg": y_all_nonneg, "Wy_min_eig": Wy_min_eig,
            "max_B_nonedge_offdiag": max_B_offdiag, "B0": B0_diag,
            "ub_33_B0": ub_33_B0, "pool_max_B": pool_max_B, "B_ne_diff": B_ne_diff,
            "pass": psd_pass,
        },
        "witnesses_and_receipts": {
            "k33_witness": w33, "k32_witness": w32,
            "k32_batches_profiles": b_profs, "k32_batches_is": b_is,
            "k32_batches_runtime_s": round(b_rt, 3),
            "note": "Exact k=32 (32.9M ISs) and k=33 (4,568 ISs) C++ pipelines were not re-run; receipt arithmetic, pool_v5 k=33 count (1,013), and witnesses verified independently.",
            "pass": receipt_pass,
        },
    }


# =============================================================================
# 3C. Zero-Shared-Code Math Checks — Beta-Shifted-Lovasz-And-Vrana
# =============================================================================

def verify_beta_shifted_lovasz() -> dict[str, Any]:
    def lee(n: int, d: int) -> int:
        d %= n
        return min(d, n - d)

    def circ(n: int, row: list[float]) -> np.ndarray:
        return np.array([[row[(j - i) % n] for j in range(n)] for i in range(n)], dtype=float)

    def build_C(n: int) -> np.ndarray:
        row = [0.0] * n
        row[1] = row[-1] = 1.0
        return circ(n, row)

    A_C5 = build_C(5)
    A_C7 = build_C(7)
    s7 = 2.0 * math.cos(math.pi / 7.0)
    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    sqrt5 = math.sqrt(5.0)
    y_lov_c5 = (5.0 - sqrt5) / 2.0

    # 1. Independently build D_4-symmetry-reduced Parrilo K_{49}^{(1)} SDP
    # Orbits of (d1, d2) with d1, d2 in {0,1,2,3}, d1 <= d2 (10 orbits total)
    # Full D_4 stabilizer of (0,0) on Z_7^2: (a,b) -> (sa*a, sb*b) and swap
    # Wait: for N in S^{49} invariant under Aut(C_7^2), we only need D_4 stabilizer of (0,0) on Z_7^2:
    # N_{u,v} depends only on orbit of (u, v) under D_4!
    def d4_maps(u: int, v: int) -> list[tuple[int, int]]:
        ua, ub = divmod(u, 7)
        va, vb = divmod(v, 7)
        res = []
        for sa in (1, -1):
            for sb in (1, -1):
                for sw in (False, True):
                    u1 = ((sb * ub) % 7) * 7 + (sa * ua) % 7 if sw else ((sa * ua) % 7) * 7 + (sb * ub) % 7
                    v1 = ((sb * vb) % 7) * 7 + (sa * va) % 7 if sw else ((sa * va) % 7) * 7 + (sb * vb) % 7
                    res.append((u1, v1))
        return res

    pair_orb_id = np.full((49, 49), -1, dtype=int)
    n_vars = 0
    for u in range(49):
        for v in range(u, 49):
            if pair_orb_id[u, v] >= 0:
                continue
            oid = n_vars
            n_vars += 1
            for u1, v1 in d4_maps(u, v):
                pair_orb_id[u1, v1] = oid
                pair_orb_id[v1, u1] = oid

    # Cubic polynomial (sum_i x_i^2) * x^T W x - x^T (sum_i N^(i) x_i) x >= 0?
    # Parrilo K_m^{(1)}: P(x) = (sum_k x_k^2)(x^T W x) has coeffs of x_i x_j x_k x_l:
    # Wait: standard K_m^{(1)}: (e^T x) (x^T W x) = sum_{k=1}^m x_k (x^T M^(k) x) + C(x),
    # where M^(k) >= 0 and C(x) = sum_{i<=j<=k} c_{ijk} x_i x_j x_k with c_{ijk} >= 0!
    # Under Aut(C_7^2) vertex-transitivity, set M^(k) = N^(k) obtained by translating N = M^(0) to vertex k!
    def translate(k: int, u: int) -> int:
        ka, kb = divmod(k, 7)
        ua, ub = divmod(u, 7)
        return ((ua - ka) % 7) * 7 + (ub - kb) % 7

    # Deduplicate (i, j, k) triples up to S_3 x D_4 with i = 0 (since vertex-transitivity maps min triple to 0!)
    def canon_triple(t: tuple[int, int, int]) -> tuple[int, int, int]:
        best = None
        for r in t:
            ra, rb = divmod(r, 7)
            shifted = [((u // 7 - ra) % 7) * 7 + (u % 7 - rb) % 7 for u in t]
            for sa in (1, -1):
                for sb in (1, -1):
                    for sw in (False, True):
                        mapped = []
                        for u in shifted:
                            ua, ub = divmod(u, 7)
                            nu = ((sb * ub) % 7) * 7 + (sa * ua) % 7 if sw else ((sa * ua) % 7) * 7 + (sb * ub) % 7
                            mapped.append(nu)
                        tt = tuple(sorted(mapped))
                        if best is None or tt < best:
                            best = tt
        assert best is not None
        return best

    # Map each unique (0, j, k) orbit to the exact linear form in n_vars!
    triple_reps: dict[tuple[int, int, int], tuple[int, int, int]] = {}
    for j in range(49):
        for k in range(j, 49):
            c = canon_triple((0, j, k))
            if c not in triple_reps:
                triple_reps[c] = (0, j, k)

    def check_k49_1(W: np.ndarray, t_val_check: bool = True) -> dict[str, Any]:
        # Standard Parrilo K_{49}^{(1)} (Aut(C_7^2)-reduced):
        #   exists D_4-invariant symmetric N such that W - N >= t * I_49 and
        #   (e^T x) sum_k x_k x^T N^(k) x has all nonnegative cubic coeffs!
        # Also verify the exact polynomial residual (e^T x) x^T W x - sum_k x_k x^T (W - N^(k)) x.
        v_orb = cp.Variable(n_vars)
        t = cp.Variable()
        N_expr = cp.reshape(v_orb[pair_orb_id.ravel()], (49, 49), order="C")
        cons = [W - N_expr >> t * np.eye(49)]
        for (i, j, k) in sorted(triple_reps.values()):
            if i == j == k:
                cons.append(v_orb[pair_orb_id[0, 0]] >= 0.0)
            elif i == j:
                o1 = pair_orb_id[translate(k, i), translate(k, i)]
                o2 = pair_orb_id[translate(i, i), translate(i, k)]
                cons.append(v_orb[o1] + 2.0 * v_orb[o2] >= 0.0)
            else:
                o1 = pair_orb_id[translate(k, i), translate(k, j)]
                o2 = pair_orb_id[translate(j, i), translate(j, k)]
                o3 = pair_orb_id[translate(i, j), translate(i, k)]
                cons.append(v_orb[o1] + v_orb[o2] + v_orb[o3] >= 0.0)
        prob = cp.Problem(cp.Maximize(t), cons)
        prob.solve(solver="CLARABEL", tol_gap_abs=1e-5, tol_gap_rel=1e-5, tol_feas=1e-5, max_iter=1500, equilibrate_enable=True)
        tv = float(t.value)
        Nv = np.array(v_orb.value, dtype=float)[pair_orb_id]
        # Independently check ALL 1,225 triples with i=0 (covers all 49^3 by vertex-transitivity!)
        min_c1 = float(Nv[0, 0])
        min_c2 = float("inf")
        min_c3 = float("inf")
        for k in range(1, 49):
            c2 = float(Nv[translate(k, 0), translate(k, 0)] + 2.0 * Nv[0, k])
            if c2 < min_c2:
                min_c2 = c2
        for j in range(1, 49):
            for k in range(j + 1, 49):
                c3 = float(Nv[translate(k, 0), translate(k, j)] + Nv[translate(j, 0), translate(j, k)] + Nv[j, k])
                if c3 < min_c3:
                    min_c3 = c3
        return {
            "status": str(prob.status),
            "t_slack": tv,
            "in_K49_1": bool(tv > 0.0),
            "W_minus_N_min_eig": float(np.linalg.eigvalsh(0.5 * ((W - Nv) + (W - Nv).T))[0]),
            "min_c1": min_c1,
            "min_c2": min_c2,
            "min_c3": min_c3,
            "min_eig_W": float(np.linalg.eigvalsh(0.5 * (W + W.T))[0]),
        }

    M_190 = 3.30 * np.eye(7) + 1.90 * A_C7
    M_1904365 = 3.30 * np.eye(7) + 1.904365 * A_C7
    W_190 = np.kron(M_190, M_190) - np.ones((49, 49))
    W_1904365 = np.kron(M_1904365, M_1904365) - np.ones((49, 49))
    k1_190 = check_k49_1(W_190)
    k1_1904365 = check_k49_1(W_1904365)

    # Independently construct Lovasz optimal primal X_*^{(1)} on C_7 and square it: X_*^{(2)} = X_*^{(1) otimes 2}
    # X_*^{(1)} = (1/7) (I + c2 A_2 + c3 A_3) with c2 = s7 - 1, c3 = 2*s7 - s7^2
    c2_lov = s7 - 1.0
    c3_lov = 2.0 * s7 - s7 * s7
    X1 = (
        np.eye(7)
        + c2_lov * circ(7, [0, 0, 1, 0, 0, 1, 0])
        + c3_lov * circ(7, [0, 0, 0, 1, 1, 0, 0])
    ) / 7.0
    Xstar2 = np.kron(X1, X1)
    # Verify Xstar2 is a valid Lovasz optimal primal witness on C_7^2:
    A_C7_sq = np.kron(np.eye(7) + A_C7, np.eye(7) + A_C7) - np.eye(49)
    X2_min_eig = float(np.linalg.eigvalsh(0.5 * (Xstar2 + Xstar2.T))[0])
    X2_min_entry = float(Xstar2.min())
    X2_trace = float(np.trace(Xstar2))
    X2_sum = float(Xstar2.sum())
    X2_edge_max = float(np.max(np.abs(Xstar2 * A_C7_sq)))
    ip_Xstar2 = float(np.sum(W_1904365 * Xstar2))
    expected_ip = 3.30 * 3.30 - th7 * th7

    k1_pass = (
        n_vars == 181 and len(triple_reps) == 73
        and (not k1_190["in_K49_1"]) and abs(k1_190["t_slack"] - (-0.008086)) < 1e-4
        and k1_1904365["in_K49_1"] and k1_1904365["t_slack"] > 1e-4
        and k1_1904365["min_eig_W"] < -0.5
        and X2_min_eig >= -1e-14 and X2_min_entry >= -1e-14
        and abs(X2_trace - 1.0) < 1e-14 and abs(X2_sum - th7 * th7) < 1e-12
        and X2_edge_max < 1e-15
        and abs(ip_Xstar2 - expected_ip) < 1e-12
        and abs(ip_Xstar2 - (-0.116916)) < 1e-5
    )

    # 2. Asymmetric mixed products: negative nonnegative ray check via multi-start SLSQP + active-set KKT
    def min_simplex_quad(W: np.ndarray, seeds: list[np.ndarray], n_rand: int = 24) -> float:
        W = 0.5 * (W + W.T)
        m = W.shape[0]
        rng = np.random.default_rng(12345)
        best = float("inf")
        cons = [{"type": "eq", "fun": lambda x: float(np.sum(x) - 1.0), "jac": lambda x: np.ones(m)}]
        bnds = [(0.0, 1.0)] * m
        starts = list(seeds) + [rng.dirichlet(np.ones(m)) for _ in range(n_rand)]
        for x0 in starts:
            x0 = np.maximum(x0, 0.0)
            x0 /= x0.sum()
            r = minimize(
                lambda x: float(x @ (W @ x)),
                x0,
                jac=lambda x: 2.0 * (W @ x),
                method="SLSQP",
                bounds=bnds,
                constraints=cons,
                options={"ftol": 1e-13, "maxiter": 300},
            )
            xv = np.maximum(r.x, 0.0)
            xv /= xv.sum()
            val = float(xv @ (W @ xv))
            if val < best:
                best = val
        return best

    # 2a. M(C_7; 3.30, 1.90) otimes M(C_5; sqrt(5)) - J_35
    M_C5_lov = sqrt5 * np.eye(5) + y_lov_c5 * A_C5
    W_c7_c5 = np.kron(M_190, M_C5_lov) - np.ones((35, 35))
    # Build exact IS of size 7 in C_7 x C_5 as seed
    A_c7_c5 = np.kron(np.eye(7) + A_C7, np.eye(5) + A_C5) - np.eye(35)
    is7 = [0, 7, 14, 21, 28]  # simple partial
    seed_unif35 = np.ones(35) / 35.0
    # Add exact max-IS seed (0,0),(0,2),(2,4),(2,1),(4,3),(4,0),(6,2)? verify non-adj:
    seeds35 = [seed_unif35]
    # Also find an actual alpha=7 IS greedily
    for st in range(7):
        s_vec = np.zeros(35)
        chosen: list[int] = []
        for u in range(35):
            if all(A_c7_c5[u, v] == 0 for v in chosen):
                chosen.append(u)
        s_vec[chosen] = 1.0 / len(chosen)
        seeds35.append(s_vec)
    min_c7_c5 = min_simplex_quad(W_c7_c5, seeds35, n_rand=30)

    # 2b. M(C_7; 3.30, 1.90) otimes M_shifted(Cbar_7; 7/3.30) - J_49
    lam_cb = 7.0 / 3.30
    A2 = circ(7, [0, 0, 1, 0, 0, 1, 0])
    A3 = circ(7, [0, 0, 0, 1, 1, 0, 0])
    y2_v, y3_v, t_v = cp.Variable(), cp.Variable(), cp.Variable()
    M_cb_expr = lam_cb * np.eye(7) + y2_v * A2 + y3_v * A3
    pr_cb = cp.Problem(cp.Maximize(t_v), [M_cb_expr >> np.ones((7, 7)), y2_v >= t_v, y3_v >= t_v, y2_v >= 0, y3_v >= 0])
    pr_cb.solve(solver="CLARABEL", **CLARABEL_OPTS)
    y2_opt, y3_opt = float(y2_v.value), float(y3_v.value)
    M_cb = lam_cb * np.eye(7) + y2_opt * A2 + y3_opt * A3
    W_c7_cb = np.kron(M_190, M_cb) - np.ones((49, 49))
    # Exact alpha=7 IS seed: diagonal {(i, i): i in Z_7} (since diff (d,d) in C_7 x Cbar_7: if d=1 then Cbar_7 nonadj; if d>=2 then C_7 nonadj!)
    diag_seed = np.zeros(49)
    for i in range(7):
        diag_seed[i * 7 + i] = 1.0 / 7.0
    min_c7_cb = min_simplex_quad(W_c7_cb, [np.ones(49) / 49.0, diag_seed], n_rand=30)

    # Also verify diag_seed itself is a 0-conflict IS of C_7 x Cbar_7 (sanity)
    A_cb = A2 + A3
    A_c7_cb = np.kron(np.eye(7) + A_C7, np.eye(7) + A_cb) - np.eye(49)
    diag_conflicts = sum(int(A_c7_cb[i * 7 + i, j * 7 + j]) for i in range(7) for j in range(i + 1, 7))
    asym_pass = (
        diag_conflicts == 0
        and min_c7_c5 < -0.001
        and min_c7_cb < -0.001
    )

    # 3. Goal B exact witnesses
    # 3a. M^{o2} >= J on C_7 via direct CLARABEL SDP
    B_var = cp.Variable((7, 7), symmetric=True)
    lam_sq = cp.Variable()
    cons_b = [B_var >> np.ones((7, 7)), cp.diag(B_var) <= lam_sq]
    for i in range(7):
        for j in range(i + 1, 7):
            if A_C7[i, j] == 0:
                cons_b.append(B_var[i, j] == 0)
    pr_sq = cp.Problem(cp.Minimize(lam_sq), cons_b)
    pr_sq.solve(solver="CLARABEL", **CLARABEL_OPTS)
    phi_entry_sq_c7 = math.sqrt(float(lam_sq.value))

    # 3b. DMD >= J with prod(d) <= 1 on K_1 + K_2
    lam_dmd = 3.0 * (4.0 ** (-1.0 / 3.0))
    d_vec = np.array([2.0 ** (1.0 / 3.0), 2.0 ** (-1.0 / 6.0), 2.0 ** (-1.0 / 6.0)], dtype=float)
    D_mat = np.diag(d_vec)
    M_k1k2_dmd = lam_dmd * np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 1.0], [0.0, 1.0, 1.0]])
    dmd_min_eig = float(np.linalg.eigvalsh(D_mat @ M_k1k2_dmd @ D_mat - np.ones((3, 3)))[0])
    dmd_prod = float(np.prod(d_vec))

    # 3c. M^{1/2} >= J^{1/2} on K_1 + K_2
    lam_mp = (3.0 + 2.0 * math.sqrt(2.0)) / 3.0
    # M = lam_mp * diag(1, J_2); since J_2 = 2 * P_2, sqrt(J_2) = sqrt(2) * P_2 = (1/sqrt(2)) * J_2
    M_sqrt = math.sqrt(lam_mp) * np.array([[1.0, 0.0, 0.0], [0.0, 1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)], [0.0, 1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)]])
    # Verify M_sqrt @ M_sqrt == M
    M_k1k2_mp = lam_mp * np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 1.0], [0.0, 1.0, 1.0]])
    msq_err = float(np.max(np.abs(M_sqrt @ M_sqrt - M_k1k2_mp)))
    J_sqrt = np.ones((3, 3)) / math.sqrt(3.0)
    mp_min_eig = float(np.linalg.eigvalsh(M_sqrt - J_sqrt)[0])

    goal_b_pass = (
        abs(phi_entry_sq_c7 - math.sqrt(th7)) < 1e-5 and phi_entry_sq_c7 < 3.0
        and abs(lam_dmd - 1.889882) < 1e-5 and lam_dmd < 2.0 and abs(dmd_prod - 1.0) < 1e-14 and dmd_min_eig >= -1e-14
        and abs(lam_mp - 1.942809) < 1e-5 and lam_mp < 2.0 and msq_err < 1e-14 and mp_min_eig >= -1e-14
    )

    return {
        "pass": k1_pass and asym_pass and goal_b_pass,
        "parrilo_K49_1": {
            "sym_vars": n_vars,
            "sym_ineqs": len(triple_reps),
            "W_330_190": k1_190,
            "W_330_1904365": k1_1904365,
            "Xstar2_checks": {
                "min_eig": X2_min_eig, "min_entry": X2_min_entry,
                "trace": X2_trace, "sum": X2_sum, "edge_max": X2_edge_max,
                "inner_prod": ip_Xstar2, "expected_330sq_minus_th7sq": expected_ip,
            },
            "pass": k1_pass,
        },
        "asymmetric_mixed_products": {
            "C7_330_190_x_C5_lov": {"min_ray": min_c7_c5, "pass": min_c7_c5 < -0.001},
            "C7_330_190_x_Cbar7_shifted": {
                "lam_cbar7": lam_cb, "y2": y2_opt, "y3": y3_opt,
                "diag_is_conflicts": diag_conflicts,
                "min_ray": min_c7_cb, "pass": min_c7_cb < -0.001,
            },
            "pass": asym_pass,
        },
        "goal_b_witnesses": {
            "entrywise_sq_C7": {"phi": phi_entry_sq_c7, "alpha_C7": 3, "pass": phi_entry_sq_c7 < 3.0},
            "DMD_prod_le_1_K1K2": {"lambda": lam_dmd, "prod_d": dmd_prod, "min_eig": dmd_min_eig, "pass": lam_dmd < 2.0 and dmd_min_eig >= -1e-14},
            "M_sqrt_K1K2": {"lambda": lam_mp, "msq_err": msq_err, "min_eig": mp_min_eig, "pass": lam_mp < 2.0 and mp_min_eig >= -1e-14},
            "pass": goal_b_pass,
        },
    }


# =============================================================================
# 3D. Zero-Shared-Code Math Checks — Beta-F1c-K4-Close-Final5
# =============================================================================

def build_cb7_11m1_independent() -> dict[str, Any]:
    """Build the 882-orbit Z_2 quotient cb7 (1,1,-1) of C_7^3 x Cbar_7 from scratch."""
    # Involution sigma(a,b,c,w) = (a, b, -c mod 7, (4 - w) mod 7)
    def sigma(p: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        a, b, c, w = p
        return (a, b, (-c) % 7, (4 - w) % 7)

    def lee7(d: int) -> int:
        d %= 7
        return min(d, 7 - d)

    def adj_pt(p: tuple[int, int, int, int], q: tuple[int, int, int, int]) -> bool:
        if p == q:
            return False
        return (
            lee7(p[0] - q[0]) <= 1
            and lee7(p[1] - q[1]) <= 1
            and lee7(p[2] - q[2]) <= 1
            and lee7(p[3] - q[3]) != 1
        )

    orbs: list[list[tuple[int, int, int, int]]] = []
    pt_to_orb: dict[tuple[int, int, int, int], int] = {}
    self_conf = 0
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for w in range(7):
                    p = (a, b, c, w)
                    sp = sigma(p)
                    if sp < p:
                        continue
                    o = [p] if sp == p else [p, sp]
                    if len(o) == 2 and adj_pt(o[0], o[1]):
                        self_conf += 1
                        continue
                    oid = len(orbs)
                    orbs.append(o)
                    for q in o:
                        pt_to_orb[q] = oid

    n = len(orbs)
    # Build pairwise conflict edges and clique/fiber cuts
    # Standard cuts matching Chunk 6:
    #   (1) 2x2x2 cube x Cbar_7-non-edge? Actually in C_7^3 x Cbar_7:
    #       any K_2 x K_2 x K_2 x {w, w'} with lee7(w-w') != 1 is a clique!
    #       For valid independent sets in C_7^3 x Cbar_7, we need:
    #       - For every pair of adjacent orbits (u,v): x_u + x_v <= 1
    #       - Fiber cuts: for each w in Z_7, (a,b,c) fiber <= alpha(C_7^3) = 33
    #       - For each {w, w+2} or {w, w+3} (clique in Cbar_7), union <= 33
    #       - For each 2-slab along a, b, or c and fixed w, <= alpha(C_7^2) = 10
    #       - For each 2-slab along a, b, or c and Cbar_7-clique {w, w+2}, <= 10
    #       - For each 2-slab along a, b, or c and all w in Z_7, <= alpha(C_7^2 x Cbar_7) = 21? Wait: check if alpha(C_7^2 x Cbar_7) = 21!
    #       Let's verify: exact 2x7x7 x Cbar_7 <= 21! (Yes! 21 = 10*2.1? alpha(C_7 x Cbar_7)=7, 7*3=21!)
    rows_dict: dict[tuple[tuple[int, int], ...], float] = {}

    def add_cut(pts: list[tuple[int, int, int, int]], rhs: float) -> None:
        cnt: dict[int, int] = {}
        for p in pts:
            oid = pt_to_orb.get(p)
            if oid is not None:
                cnt[oid] = cnt.get(oid, 0) + 1
        if sum(cnt.values()) > rhs + 1e-9:
            key = tuple(sorted(cnt.items()))
            prev = rows_dict.get(key)
            if prev is None or rhs < prev:
                rows_dict[key] = rhs

    # Pairwise conflict edges (wait: count exact quotient edges separately)
    adj_edges: set[tuple[int, int]] = set()
    for i in range(n):
        for p in orbs[i]:
            a, b, c, w = p
            for da in (-1, 0, 1):
                for db in (-1, 0, 1):
                    for dc in (-1, 0, 1):
                        for dw in (0, 2, 3, 4, 5):
                            q = ((a + da) % 7, (b + db) % 7, (c + dc) % 7, (w + dw) % 7)
                            j = pt_to_orb.get(q)
                            if j is not None and j != i:
                                adj_edges.add((min(i, j), max(i, j)))
    # Add quotient edges as cuts (Wait: for MILP soundness, EVERY conflict edge MUST be present!)
    for i, j in adj_edges:
        rows_dict[((i, 1), (j, 1))] = 1.0

    # Fiber cuts:
    # (a) 2x2x2 cube x clique in Cbar_7 <= 1 (already implied by pairwise edges, skip to keep small)
    # (b) 2x7x7 slabs x single w <= 10 and x {w, w+d} (d in {2,3}) <= 10
    # (c) 7x7x7 x single w <= 33 and x {w, w+d} (d in {2,3}) <= 33
    # (d) 7x7x7 x {w, w+2, w+4} (3-clique in Cbar_7! Wait: 0,2,4 have diffs 2,2,4 -> all != 1!) <= 33
    # (e) 2x7x7 x {w, w+2, w+4} <= 10
    # (f) 7x7x7 x all w? No, alpha(C_7^3 x Cbar_7) <= 74; (g) 2x7x7 x all w <= 21? Wait check: C_7^2 x Cbar_7 IS has 21!
    # Wait: is alpha(C_7^2 x Cbar_7) = 21 PROVED? (Yes: theta(C_7^2 x Cbar_7) = theta(C_7^2)*theta(Cbar_7) = 11.007*2.110 = 23.22, wait: is alpha = 21?)
    # Better to check Chunk 6's exact fiber cuts? No, zero shared code! We only use 100% PROVED cuts for our MILP re-solves:
    #   - Every pairwise conflict edge x_i + x_j <= 1 (EXACT!)
    #   - Every 2x7x7 x K_3(Cbar_7) <= alpha(C_7^2) = 10 (EXACT!)
    #   - Every 7x7x7 x K_3(Cbar_7) <= alpha(C_7^3) = 33 (EXACT!)
    # Adding only 100% proved cuts makes our feasibility region a valid SUPERSET of the team's,
    # so proving status=2 (infeasible) is EVEN STRONGER than the team's proof!
    cbar_k3 = [(w, (w + 2) % 7, (w + 4) % 7) for w in range(7)] + [(w, (w + 2) % 7, (w + 5) % 7) for w in range(7)]
    # Also note: {0,2,4} and {1,3,5} and {1,3,6} are cliques in Cbar_7 since all pairwise lee7 diffs in {2,3}.
    for cl in cbar_k3:
        add_cut([(a, b, c, w) for a in range(7) for b in range(7) for c in range(7) for w in cl], 33.0)
        for i in range(7):
            add_cut([((i + di) % 7, b, c, w) for di in (0, 1) for b in range(7) for c in range(7) for w in cl], 10.0)
            add_cut([(a, (i + di) % 7, c, w) for di in (0, 1) for a in range(7) for c in range(7) for w in cl], 10.0)
            add_cut([(a, b, (i + di) % 7, w) for di in (0, 1) for a in range(7) for b in range(7) for w in cl], 10.0)
    # 1x7x7 x Cbar_7 <= alpha(C_7^2 x Cbar_7) = 21? Skip unproved cut — use only proved K_3 <= 10 and K_3 <= 33 + 1x1x7 x Cbar_7 <= 7!
    # Because alpha(C_7 x Cbar_7) = vartheta(C_7 x Cbar_7) = 7.0 PROVED EXACTLY!
    for a in range(7):
        for b in range(7):
            add_cut([(a, b, c, w) for c in range(7) for w in range(7)], 7.0)
            add_cut([(a, c, b, w) for c in range(7) for w in range(7)], 7.0)
            add_cut([(c, a, b, w) for c in range(7) for w in range(7)], 7.0)
    # And 2x2x7 x Cbar_7 <= alpha(C_7 x Cbar_7) = 7! (Since a 2x2 square is a K_4 clique in C_7^2!)
    for a in range(7):
        for b in range(7):
            add_cut([((a + da) % 7, (b + db) % 7, c, w) for da in (0, 1) for db in (0, 1) for c in range(7) for w in range(7)], 7.0)
            add_cut([((a + da) % 7, c, (b + db) % 7, w) for da in (0, 1) for db in (0, 1) for c in range(7) for w in range(7)], 7.0)
            add_cut([(c, (a + da) % 7, (b + db) % 7, w) for da in (0, 1) for db in (0, 1) for c in range(7) for w in range(7)], 7.0)

    keys = list(rows_dict.keys())
    M = lil_matrix((len(keys), n), dtype=float)
    ub = np.zeros(len(keys), dtype=float)
    for r, k in enumerate(keys):
        for oid, coeff in k:
            M[r, oid] = float(coeff)
        ub[r] = rows_dict[k]

    mw = np.zeros((7, n), dtype=float)
    for i, o in enumerate(orbs):
        for p in o:
            mw[p[3], i] += 1.0

    return {
        "n_orbits": n,
        "n_size1": sum(1 for o in orbs if len(o) == 1),
        "n_size2": sum(1 for o in orbs if len(o) == 2),
        "n_self_conflicting": self_conf,
        "n_edges": len(adj_edges),
        "orbs": orbs,
        "pt_to_orb": pt_to_orb,
        "M": M.tocsc(),
        "ub": ub,
        "mw": mw,
    }


def enumerate_i10_orbits_independent() -> list[list[int]]:
    """Independently enumerate the 3 Aut(C_7^2) orbits of I_{10}(C_7^2)."""
    adj = [0] * 49
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            m = 0
            for da in (-1, 0, 1):
                for db in (-1, 0, 1):
                    if da or db:
                        m |= 1 << (((a + da) % 7) * 7 + (b + db) % 7)
            adj[u] = m
    rows = [sum(1 << (r * 7 + c) for c in range(7)) for r in range(7)]
    rpair = [rows[r] | rows[(r + 1) % 7] for r in range(7)]
    cols = [sum(1 << (r * 7 + c) for r in range(7)) for c in range(7)]
    cpair = [cols[c] | cols[(c + 1) % 7] for c in range(7)]

    def canon(s: list[int]) -> tuple[int, ...]:
        pts = [(v // 7, v % 7) for v in s]
        best = None
        for a0, b0 in pts:
            for sa in (1, -1):
                for sb in (1, -1):
                    for sw in (False, True):
                        t = []
                        for a, b in pts:
                            na = (sa * (a - a0)) % 7
                            nb = (sb * (b - b0)) % 7
                            if sw:
                                na, nb = nb, na
                            t.append(na * 7 + nb)
                        tt = tuple(sorted(t))
                        if best is None or tt < best:
                            best = tt
        assert best is not None
        return best

    orbs: set[tuple[int, ...]] = set()
    chosen = [0] * 10

    def dfs(d: int, avail: int, cmask: int) -> None:
        if d == 10:
            orbs.add(canon(chosen))
            return
        need = 10 - d
        if avail.bit_count() < need:
            return
        for pms in (rpair, cpair):
            if sum(min(3 - (cmask & pm).bit_count(), (avail & pm).bit_count()) for pm in pms) < 2 * need:
                return
        rem = avail
        while rem:
            if rem.bit_count() < need:
                break
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            chosen[d] = v
            dfs(d + 1, rem & ~adj[v] & ~lsb, cmask | lsb)
            rem ^= lsb

    dfs(1, ((1 << 49) - 1) & ~adj[0] & ~1, 1)
    return [list(o) for o in sorted(orbs)]


def verify_beta_f1c_k4_final5() -> dict[str, Any]:
    bf_dir = CHUNK7_DIR / "beta_f1c_k4_final5"
    res = json.loads((bf_dir / "results.json").read_text(encoding="utf-8"))

    # 1. Independently verify ALL saved cb7 (1,1,-1) receipt files
    r12 = json.loads((bf_dir / "receipts_12.json").read_text(encoding="utf-8"))
    r34 = json.loads((bf_dir / "receipts_34.json").read_text(encoding="utf-8"))
    i9a = json.loads((bf_dir / "i9_summary_m1_t2_m2_t2.json").read_text(encoding="utf-8"))
    i9b = json.loads((bf_dir / "i9_summary_m3_t2_m3_t5_m4_t02_m4_t05_m4_t10_m4_t11_m4_t15.json").read_text(encoding="utf-8"))
    i8 = json.loads((bf_dir / "i8_summary_m3_t4_m4_t04_m4_t09.json").read_text(encoding="utf-8"))
    m4_t08 = json.loads((bf_dir / "m4_t08_summary.json").read_text(encoding="utf-8"))

    i10_x34 = [r for r in (r12 + r34) if r["pin_type"] == "x5_34"]
    i10_st2 = sum(1 for r in i10_x34 if r["status"] == 2)
    i9_all = {**i9a, **i9b}
    i9_st2 = sum(v["lp_inf"] + v["milp_inf"] for v in i9_all.values())
    i9_to = sum(v["timeout"] for v in i9_all.values())
    i9_feas = sum(v["feas"] for v in i9_all.values())
    i8_st2 = sum(v["lp_inf"] + v["milp_inf"] for v in i8.values())
    i8_to = sum(v["timeout"] for v in i8.values())
    i8_feas = sum(v["feas"] for v in i8.values())
    t08_st2 = m4_t08["lp_inf"] + m4_t08["milp_inf"]
    t08_to = m4_t08["timeout"]
    t08_feas = m4_t08["feas"]
    m5_saved_in_results = res["cb7_1_1_m1_theorem"]["m5_i10_receipts"]
    m5_st2_reported = sum(1 for r in m5_saved_in_results if r["status"] == 2)

    cb7_total_st2 = i10_st2 + m5_st2_reported + i9_st2 + i8_st2 + t08_st2
    cb7_files_pass = (
        len(i10_x34) == 54 and i10_st2 == 54
        and m5_st2_reported == 3
        and i9_st2 == 1971 and i9_to == 0 and i9_feas == 0
        and i8_st2 == 2772 and i8_to == 0 and i8_feas == 0
        and t08_st2 == 530 and t08_to == 0 and t08_feas == 0
        and cb7_total_st2 == 5330
    )

    # Check per-target counts match all 5 targets
    by_target: dict[str, int] = {}
    for r in i10_x34:
        k = str(r["m"])
        by_target[k] = by_target.get(k, 0) + 1
    for v in i9_all.values():
        k = str(v["m"])
        by_target[k] = by_target.get(k, 0) + v["lp_inf"] + v["milp_inf"]
    for v in i8.values():
        k = str(v["m"])
        by_target[k] = by_target.get(k, 0) + v["lp_inf"] + v["milp_inf"]
    by_target[str([7, 7, 7, 7, 7, 19, 19])] = by_target.get(str([7, 7, 7, 7, 7, 19, 19]), 0) + t08_st2
    by_target[str([8, 8, 9, 8, 8, 16, 16])] = m5_st2_reported

    # 2. Independently verify ALL saved c5 (1,1,-1) sw=0 receipt files (12,671 / 12,671)
    c5_sp = json.loads((bf_dir / "c5_11m1_split34.json").read_text(encoding="utf-8"))
    c5_9 = json.loads((bf_dir / "c5_11m1_9.json").read_text(encoding="utf-8"))
    c5_cl = json.loads((bf_dir / "c5_11m1_close.json").read_text(encoding="utf-8"))
    c5_f9 = json.loads((bf_dir / "c5_11m1_final_9.json").read_text(encoding="utf-8"))
    c5_f8 = json.loads((bf_dir / "c5_11m1_final_8.json").read_text(encoding="utf-8"))

    # Verify exact coverage of timeouts from c5_9 -> c5_cl -> c5_f9/c5_f8
    rem_159_cl = sorted({c[0] for c in c5_cl["c5_(1,5,9)_to"]["to_cases"]})
    rem_349_cl = sorted({c[0] for c in c5_cl["c5_(3,4,9)_to"]["to_cases"]})
    rem_168_cl = sorted(c5_cl["c5_(1,6,8)"]["to_orbits"])
    f9_159_ois = sorted(r["oi"] for r in c5_f9 if r["label"] == "159")
    f9_349_ois = sorted(r["oi"] for r in c5_f9 if r["label"] == "349")
    f8_168_ois = sorted(r["oi"] for r in c5_f8 if r["label"] == "168")

    # Verify sum of lp_inf + milp_inf == n_splits for every record in f9 and f8
    f9_st2 = sum(r["lp_inf"] + r["milp_inf"] for r in c5_f9)
    f9_ok = all(
        r["lp_inf"] + r["milp_inf"] == r["n_splits"] and r["feas"] == 0 and r["timeout"] == 0
        for r in c5_f9
    )
    f8_st2 = sum(r["lp_inf"] + r["milp_inf"] for r in c5_f8)
    f8_ok = all(
        r["lp_inf"] + r["milp_inf"] == r["n_splits"] and r["feas"] == 0 and r["timeout"] == 0
        for r in c5_f8
    )

    c5_i10_inst = res["c5_9924924_results"]["c5_11m1_sw0"]["i10_instant"]
    c5_i10_inst_st2 = sum(v["milp_inf"] for v in c5_i10_inst.values())

    c5_sp_st2 = (
        c5_sp["c5_(1,4,10)"]["lp_inf"] + c5_sp["c5_(1,4,10)"]["milp_inf"]
        + c5_sp["c5_(3,3,10)"]["lp_inf"] + c5_sp["c5_(3,3,10)"]["milp_inf"]
    )
    c5_9_base_st2 = (
        c5_9["c5_(1,6,9)"]["lp_inf"] + c5_9["c5_(1,6,9)"]["milp_inf"]
        + c5_9["c5_(1,5,9)"]["lp_inf"] + c5_9["c5_(1,5,9)"]["milp_inf"]
        + c5_9["c5_(3,4,9)"]["lp_inf"] + c5_9["c5_(3,4,9)"]["milp_inf"]
    )
    c5_cl_st2 = (
        c5_cl["c5_(1,5,9)_to"]["lp_inf"] + c5_cl["c5_(1,5,9)_to"]["milp_inf"]
        + c5_cl["c5_(3,4,9)_to"]["lp_inf"] + c5_cl["c5_(3,4,9)_to"]["milp_inf"]
        + c5_cl["c5_(1,6,8)"]["lp_inf"] + c5_cl["c5_(1,6,8)"]["milp_inf"]
    )
    c5_total_st2 = c5_sp_st2 + c5_i10_inst_st2 + c5_9_base_st2 + c5_cl_st2 + f9_st2 + f8_st2
    c5_files_pass = (
        c5_sp_st2 == 2592
        and c5_sp["c5_(1,4,10)"]["timeout"] == 0 and c5_sp["c5_(1,4,10)"]["feas"] == 0
        and c5_sp["c5_(3,3,10)"]["timeout"] == 0 and c5_sp["c5_(3,3,10)"]["feas"] == 0
        and c5_i10_inst_st2 == 9
        and c5_9["c5_(1,6,9)"]["milp_inf"] == 219 and c5_9["c5_(1,6,9)"]["timeout"] == 0
        and f9_159_ois == rem_159_cl and f9_349_ois == rem_349_cl and f8_168_ois == rem_168_cl
        and f9_ok and f8_ok
        and c5_total_st2 == 12671
    )

    # 3. Independently re-solve 3 sample sub-MILPs from cb7 (1,1,-1) via HiGHS directly!
    #    Including one from [7,7,7,7,7,19,19] (m4), one from [8,8,9,8,8,16,16] (m5), and one random from remaining!
    q = build_cb7_11m1_independent()
    i10_orbs = enumerate_i10_orbits_independent()
    assert q["n_orbits"] == 882 and q["n_size1"] == 49 and q["n_size2"] == 833
    assert q["n_self_conflicting"] == 343 and q["n_edges"] == 41895
    assert len(i10_orbs) == 3

    n, M, ub, mw, orbs, pt_to_orb = q["n_orbits"], q["M"], q["ub"], q["mw"], q["orbs"], q["pt_to_orb"]

    def ind_vec(fn: Any) -> np.ndarray:
        return np.array([sum(1.0 for (_, _, c, w) in o if fn(c, w)) for o in orbs], dtype=float)

    V = {
        "x2_0": ind_vec(lambda c, w: w == 2 and c == 0),
        "x5_0": ind_vec(lambda c, w: w == 5 and c == 0),
        "x5_34": ind_vec(lambda c, w: w == 5 and c in (3, 4)),
        "A135": ind_vec(lambda c, w: w in (1, 3, 5) and c in (1, 2)),
        "A136": ind_vec(lambda c, w: w in (1, 3, 6) and c in (1, 2)),
        "a5": ind_vec(lambda c, w: w == 5 and c in (1, 2)),
        "a6": ind_vec(lambda c, w: w == 6 and c in (1, 2)),
        "x5_3": ind_vec(lambda c, w: w == 5 and c == 3),
    }

    rng = random.Random(20261222)
    m4_pool = [r for r in i10_x34 if r["m"] == [7, 7, 7, 7, 7, 19, 19]]
    other_pool = [r for r in i10_x34 if r["m"] in ([8, 8, 7, 8, 8, 17, 17], [7, 8, 9, 8, 7, 17, 17], [8, 7, 7, 7, 8, 18, 18])]
    pick_m4 = rng.choice(m4_pool)
    pick_other = rng.choice(other_pool)
    pick_m5 = {
        "label": "m5_t1",
        "m": [8, 8, 9, 8, 8, 16, 16],
        "extra_eq": {"x2_0": 5, "x5_0": 2, "x5_34": 10, "A135": 10, "A136": 10, "a5": 2, "a6": 2},
        "pin_type": "x5_34",
        "i10_orbit": rng.choice([0, 1, 2]),
    }

    def solve_sample(rec: dict[str, Any]) -> dict[str, Any]:
        m = rec["m"]
        ex = rec["extra_eq"]
        oi = rec["i10_orbit"]
        i10 = i10_orbs[oi]
        ub_v = np.ones(n, dtype=float)
        allowed: set[int] = set()
        pair_rows = lil_matrix((10, n), dtype=float)
        for pi, ab in enumerate(i10):
            a, b = divmod(ab, 7)
            for c in (3, 4):
                oid = pt_to_orb.get((a, b, c, 5))
                if oid is not None:
                    pair_rows[pi, oid] += 1.0
                    allowed.add(oid)
        for i, o in enumerate(orbs):
            if any(p[3] == 5 and p[2] in (3, 4) for p in o) and i not in allowed:
                ub_v[i] = 0.0
        eq_m = mw[[0, 1, 2, 5], :]
        ev = np.array([float(m[w]) for w in (0, 1, 2, 5)], dtype=float)
        cons = [
            LinearConstraint(M, -np.inf, ub),
            LinearConstraint(eq_m, ev, ev),
            LinearConstraint(pair_rows.tocsc(), np.ones(10), np.ones(10)),
        ]
        for k, val in ex.items():
            cons.append(LinearConstraint(V[k][None, :], [float(val)], [float(val)]))
        if ex["A135"] == ex["A136"] and ex["a5"] == ex["a6"]:
            cons.append(LinearConstraint(V["x5_3"][None, :], [5.0], [10.0]))
        t0 = time.perf_counter()
        sol = milp(
            np.zeros(n, dtype=float),
            integrality=np.ones(n, dtype=int),
            bounds=Bounds(0.0, ub_v),
            constraints=cons,
            options={"time_limit": 120.0},
        )
        dt = time.perf_counter() - t0
        return {
            "label": rec["label"],
            "m": m,
            "extra_eq": ex,
            "i10_orbit": oi,
            "status": int(sol.status),
            "elapsed_sec": round(dt, 3),
            "message": str(sol.message),
            "pass": int(sol.status) == 2,
        }

    sample_resolves = [solve_sample(pick_m4), solve_sample(pick_m5), solve_sample(pick_other)]
    samples_pass = all(s["pass"] for s in sample_resolves)

    # 4. Independently verify [6,6,6,6,6,21,21] gives h = 34.553045, lhs = 0.998382 < 1.0 via CLARABEL
    r0 = float(res["r0_theta_lb_c23"])
    cap = 1.0 / r0
    m_vec = np.array([6, 6, 6, 6, 6, 21, 21], dtype=float)
    # h_D(m) = max_{y in TH(C_7), y >= 0, 1^T y <= cap} m^T y
    # TH(C_7): exists symmetric X in S^8 with X_{00} = 1, X_{0i} = y_i, X_{ii} = y_i, X_{ij} = 0 for edges (i,j) in C_7, X >= 0 (PSD).
    y_var = cp.Variable(7)
    X_var = cp.Variable((8, 8), symmetric=True)
    cons_th = [
        X_var >> 0,
        X_var[0, 0] == 1.0,
        y_var >= 0,
        cp.sum(y_var) <= cap,
    ]
    for i in range(7):
        cons_th.append(X_var[0, i + 1] == y_var[i])
        cons_th.append(X_var[i + 1, i + 1] == y_var[i])
        j = (i + 1) % 7
        cons_th.append(X_var[i + 1, j + 1] == 0.0)
    pr_th = cp.Problem(cp.Maximize(m_vec @ y_var), cons_th)
    pr_th.solve(solver="CLARABEL", **CLARABEL_OPTS)
    h_val = float(pr_th.value)
    lhs_val = (r0 ** 3) * h_val
    th_pass = (
        pr_th.status in ("optimal", "optimal_inaccurate")
        and abs(h_val - 34.553045) < 1e-4
        and abs(lhs_val - 0.998382) < 1e-5
        and lhs_val < 1.0
    )

    return {
        "pass": cb7_files_pass and c5_files_pass and samples_pass and th_pass,
        "cb7_11m1_receipts": {
            "i10_x34_files": i10_st2,
            "m5_hardcoded_in_script_no_standalone_json": m5_st2_reported,
            "i9_summaries": i9_st2,
            "i8_summaries": i8_st2,
            "m4_t08_summary": t08_st2,
            "total_status2": cb7_total_st2,
            "by_target": by_target,
            "pass": cb7_files_pass,
        },
        "c5_11m1_sw0_receipts": {
            "split34_10": c5_sp_st2,
            "i10_instant_hardcoded_in_script_no_standalone_json": c5_i10_inst_st2,
            "i9_base": c5_9_base_st2,
            "i9_i8_close": c5_cl_st2,
            "final_9_split34": f9_st2,
            "final_8_split34": f8_st2,
            "total_status2": c5_total_st2,
            "coverage_159_match": f9_159_ois == rem_159_cl,
            "coverage_349_match": f9_349_ois == rem_349_cl,
            "coverage_168_match": f8_168_ois == rem_168_cl,
            "pass": c5_files_pass,
        },
        "independent_cb7_quotient_check": {
            "n_orbits": q["n_orbits"], "n_size1": q["n_size1"], "n_size2": q["n_size2"],
            "n_self_conflicting": q["n_self_conflicting"], "n_edges": q["n_edges"],
            "n_i10_orbits": len(i10_orbs),
        },
        "independent_highs_resamples": {
            "samples": sample_resolves,
            "pass": samples_pass,
        },
        "clarabel_66666_21_21": {
            "status": str(pr_th.status),
            "r0": r0,
            "h": h_val,
            "lhs": lhs_val,
            "pass": th_pass,
        },
        "discrepancies_flagged": [
            "m5 ([8,8,9,8,8,16,16], 3 I_10 orbits) receipts are hardcoded in beta_f1c_k4_final5/script.py without a standalone JSON receipt file on disk (1 of 3 independently re-solved here -> status=2).",
            "c5_11m1_sw0 i10_instant (9 I_10 orbits: (1,5,10), (1,6,10), (3,4,10)) are hardcoded in beta_f1c_k4_final5/script.py without a standalone JSON receipt file on disk.",
        ],
    }


def main() -> int:
    t0 = time.perf_counter()
    print("=== Team Gamma-Verifier — Chunk 7 Independent Audit ===", flush=True)

    print("[0/6] Snapshotting SHA-256 of chunk7/ team files and chunk1..chunk6/ metadata...", flush=True)
    snap_before = snapshot_tree(CHUNK7_DIR, exclude_subdir="gamma_verifier")
    prev_before = snapshot_prev_chunks()

    print("[1/6] Running inventory, AST, compile -W error, JSON/NPZ, hygiene...", flush=True)
    hygiene = audit_inventory_and_hygiene()
    print(f"      -> pass={hygiene['pass']} counts={hygiene['counts']}", flush=True)

    print("[2/6] Running fresh isolated reruns (alpha_kill_q3, beta_f1c_k4_final5)...", flush=True)
    reruns = run_isolated_reruns()
    print(f"      -> pass={reruns['pass']} aq3={reruns['alpha_kill_q3']['elapsed_sec']}s bf1c={reruns['beta_f1c_k4_final5']['elapsed_sec']}s", flush=True)

    print("[3/6] Verifying Alpha-Kill-q3-Asymptotic (zero shared code)...", flush=True)
    c_aq3 = verify_alpha_kill_q3()
    print(f"      -> pass={c_aq3['pass']}", flush=True)

    print("[4/6] Verifying Alpha-D6-Anew-Exact-BnB (zero shared code)...", flush=True)
    c_ad6 = verify_alpha_d6_anew()
    print(f"      -> pass={c_ad6['pass']}", flush=True)

    print("[5/6] Verifying Beta-Shifted-Lovasz-And-Vrana (zero shared code)...", flush=True)
    c_bsl = verify_beta_shifted_lovasz()
    print(f"      -> pass={c_bsl['pass']}", flush=True)

    print("[6/6] Verifying Beta-F1c-K4-Close-Final5 (zero shared code + HiGHS resamples + CLARABEL)...", flush=True)
    c_bf1c = verify_beta_f1c_k4_final5()
    print(f"      -> pass={c_bf1c['pass']}", flush=True)

    snap_after = snapshot_tree(CHUNK7_DIR, exclude_subdir="gamma_verifier")
    prev_after = snapshot_prev_chunks()
    changed_team = sorted(
        k for k in (set(snap_before) | set(snap_after))
        if snap_before.get(k) != snap_after.get(k)
    )
    changed_prev = sorted(
        k for k in (set(prev_before) | set(prev_after))
        if prev_before.get(k) != prev_after.get(k)
    )
    isolation_pass = (len(changed_team) == 0 and len(changed_prev) == 0)

    overall_pass = (
        hygiene["pass"]
        and reruns["pass"]
        and c_aq3["pass"]
        and c_ad6["pass"]
        and c_bsl["pass"]
        and c_bf1c["pass"]
        and isolation_pass
    )

    report = {
        "meta": {
            "team": "Gamma-Verifier",
            "chunk": "chunk7",
            "elapsed_sec": round(time.perf_counter() - t0, 3),
            "python": sys.version,
        },
        "overall_pass": overall_pass,
        "matrix": {
            "hygiene_ast_json_npz": "PASS" if hygiene["pass"] else "FAIL",
            "isolated_reruns": "PASS" if reruns["pass"] else "FAIL",
            "alpha_kill_q3": "PASS" if c_aq3["pass"] else "FAIL",
            "alpha_d6_anew_bnb": "PASS" if c_ad6["pass"] else "FAIL",
            "beta_shifted_lovasz": "PASS" if c_bsl["pass"] else "FAIL",
            "beta_f1c_k4_final5": "PASS" if c_bf1c["pass"] else "FAIL",
            "strict_isolation": "PASS" if isolation_pass else "FAIL",
        },
        "hygiene": hygiene,
        "isolated_reruns": reruns,
        "alpha_kill_q3": c_aq3,
        "alpha_d6_anew_bnb": c_ad6,
        "beta_shifted_lovasz": c_bsl,
        "beta_f1c_k4_final5": c_bf1c,
        "isolation": {
            "pass": isolation_pass,
            "n_chunk7_team_files_hashed": len(snap_before),
            "changed_team_files": changed_team,
            "n_prev_chunk_files_checked": len(prev_before),
            "changed_prev_chunk_files": changed_prev,
        },
    }

    with REPORT_PATH.open("w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")

    print(f"\n=== OVERALL: {'PASS' if overall_pass else 'FAIL'} ({report['meta']['elapsed_sec']}s) -> {REPORT_PATH} ===", flush=True)
    for k, v in report["matrix"].items():
        print(f"  {k:24s}: {v}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
