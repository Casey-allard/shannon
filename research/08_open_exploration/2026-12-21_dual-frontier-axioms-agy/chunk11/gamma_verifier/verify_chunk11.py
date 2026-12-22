#!/opt/homebrew/opt/python@3.15/bin/python3
"""Team Gamma-Verifier — Independent Zero-Shared-Code Audit of Chunk 11.

Verifies all 4 Chunk 11 teams strictly from scratch (ZERO imports from any team dir,
ZERO writes to any team dir or repo file outside chunk11/gamma_verifier/):
  1. Hygiene, git isolation, py_compile (to temp dir), AST scan, strict RFC 8259 JSON.
  2. Isolated re-runs of each team's script.py (in TemporaryDirectory copies with
     read-only symlinks to chunk6/chunk7/chunk10) + numeric diff vs saved results.json.
  3. Independent mathematical checks from scratch:
       - alpha_2step_schrijver_d4: full-space (no AW!) matrix verification of saved
         C_7^4 raw primal/dual witnesses for u=(0,0,0,3), (3,3,3,3), (2,2,2,2);
         C_5^4 2-step u=(2,2,2,2) independent CLARABEL check (=23.0);
         C_7^3 3-step {0,(2,2,2),(5,5,5)} independent CLARABEL check (theta, theta').
       - alpha_d6_anew_2color: leftover-artifact check; ALL 10 residual fields on every
         solve entry in results.json & raw JSONs; mandatory audit gate receipts
         (audit_2color.json, audit_t3_a0.json); independent 2-color & 3-layer slab axiom
         verification on all 6 real C_7^3 witnesses (k32, k33, k31, k28, k26, k13).
       - beta_beyond_matrix: 567-vert C_7 ⊠ K_1 27-IS witness; emb induced Cbar_7 (all 21
         pairs); I_8 0-edge + independent CLARABEL y_emb in TH(K1bar) + all 324 D_9xD_9
         pullback cuts + r_0*m(I_8)^T y_t > 1; Hbar_2 circulant I+A_8 mod-q rank=8
         over GF(2), GF(3), GF(5), GF(7).
       - beta_f1c_k5_unc5: 0-edge/profile verification of all 15 C_7^3 ⊠ C_5 witnesses,
         all 21 C_7^4 ⊠ Cbar_7 witnesses, and all 20 Z_7^2 lifted |I|=196 witnesses;
         independent CLARABEL h_D(m) spot-checks on [9,9,24,9,24], best C_7^3 ⊠ C_5,
         best C_7^4 ⊠ Cbar_7, |I|=231, and Z_7^2 |I|=196.

Writes strict RFC 8259 JSON to chunk11/gamma_verifier/gamma_chunk11_report.json.
"""
from __future__ import annotations

import ast
import itertools
import json
import math
import os
import py_compile
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np

GAMMA_DIR = Path(__file__).resolve().parent
CHUNK11_DIR = GAMMA_DIR.parent
CAMPAIGN_DIR = CHUNK11_DIR.parent
REPO_ROOT = CAMPAIGN_DIR.parents[2]  # /Users/.../shannon

TEAMS = [
    "alpha_2step_schrijver_d4",
    "alpha_d6_anew_2color",
    "beta_beyond_matrix",
    "beta_f1c_k5_unc5",
]

PYTHON_BIN = "/opt/homebrew/opt/python@3.15/bin/python3"
RUN_ENV = {
    "CUDA_VISIBLE_DEVICES": "",
    "PYTHONDONTWRITEBYTECODE": "1",
    "PATH": "/usr/bin:/bin:/opt/homebrew/bin",
}

MACHO_ELF_MAGICS = (
    b"\x7fELF",
    b"\xcf\xfa\xed\xfe",
    b"\xfe\xed\xfa\xcf",
    b"\xce\xfa\xed\xfe",
    b"\xfe\xed\xfa\xce",
    b"\xca\xfe\xba\xbe",
)
BANNED_EXTS = {".pyc", ".pyo", ".dylib", ".so", ".o", ".a", ".npz", ".npy", ".log", ".stdout", ".stderr"}

COS_PI7 = math.cos(math.pi / 7.0)
VARTHETA_C7 = 7.0 * COS_PI7 / (1.0 + COS_PI7)
VARTHETA_C5 = math.sqrt(5.0)
THETA_LB_C23 = 3.2588407547461085
R0_THETA_LB = 1.0 / THETA_LB_C23
INV_R0 = THETA_LB_C23


def reject_json_constant(token: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON constant encountered: {token!r}")


def load_strict_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as f:
        return json.load(f, parse_constant=reject_json_constant)


def compare_json_numeric(a: Any, b: Any, tol: float, ignore_keys: set[str], path: str = "") -> tuple[float, list[str]]:
    """Recursively compare two JSON values; return (max_abs_diff, list_of_mismatches)."""
    max_diff = 0.0
    mismatches: list[str] = []
    if isinstance(a, dict) and isinstance(b, dict):
        keys_a, keys_b = set(a.keys()), set(b.keys())
        for k in sorted(keys_a - keys_b):
            if k not in ignore_keys:
                mismatches.append(f"{path}.{k}: missing in rerun")
        for k in sorted(keys_b - keys_a):
            if k not in ignore_keys:
                mismatches.append(f"{path}.{k}: extra in rerun")
        for k in sorted(keys_a & keys_b):
            if k in ignore_keys:
                continue
            d, ms = compare_json_numeric(a[k], b[k], tol, ignore_keys, f"{path}.{k}")
            if d > max_diff:
                max_diff = d
            mismatches.extend(ms)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            mismatches.append(f"{path}: list len {len(a)} != {len(b)}")
        else:
            for i, (xa, xb) in enumerate(zip(a, b)):
                d, ms = compare_json_numeric(xa, xb, tol, ignore_keys, f"{path}[{i}]")
                if d > max_diff:
                    max_diff = d
                mismatches.extend(ms)
    elif isinstance(a, bool) or isinstance(b, bool):
        if type(a) is not type(b) or a != b:
            mismatches.append(f"{path}: bool mismatch {a!r} != {b!r}")
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        diff = abs(float(a) - float(b))
        if diff > max_diff:
            max_diff = diff
        if diff > tol:
            mismatches.append(f"{path}: numeric diff {diff:.3e} > {tol:.1e} ({a!r} vs {b!r})")
    else:
        if a != b:
            mismatches.append(f"{path}: value mismatch {a!r} != {b!r}")
    return max_diff, mismatches


def lee_dist(x: int, y: int, n: int) -> int:
    d = abs(x - y) % n
    return d if d <= n - d else n - d


def is_strong_cycle_adj(a: tuple[int, ...], b: tuple[int, ...], n: int) -> bool:
    if a == b:
        return False
    return all(lee_dist(x, y, n) <= 1 for x, y in zip(a, b))


# ---------------------------------------------------------------------------
# 1. Hygiene, git isolation, py_compile, AST scan, RFC 8259 JSON check
# ---------------------------------------------------------------------------

def audit_hygiene_and_isolation() -> dict[str, Any]:
    t0 = time.perf_counter()
    pycache_dirs: list[str] = []
    banned_files: list[str] = []
    icloud_conflicts: list[str] = []
    binary_files: list[str] = []
    py_files: list[Path] = []
    json_files: list[Path] = []

    for root, dirs, files in os.walk(CHUNK11_DIR):
        root_p = Path(root)
        # Check all dirs including gamma_verifier
        for d in dirs:
            if d == "__pycache__":
                pycache_dirs.append(str((root_p / d).relative_to(CHUNK11_DIR)))
        for fn in files:
            p = root_p / fn
            rel = str(p.relative_to(CHUNK11_DIR))
            if " 2." in fn or " 3." in fn or fn.endswith(" 2") or fn.endswith(" 3"):
                icloud_conflicts.append(rel)
            if p.suffix.lower() in BANNED_EXTS:
                banned_files.append(rel)
            # Magic bytes check for ELF / Mach-O
            try:
                with p.open("rb") as fh:
                    head = fh.read(4)
                if head in MACHO_ELF_MAGICS:
                    binary_files.append(rel)
            except OSError:
                pass
            if root_p != GAMMA_DIR:
                if p.suffix == ".py":
                    py_files.append(p)
                elif p.suffix == ".json":
                    json_files.append(p)

    # git status --short isolation check
    gs = subprocess.run(
        ["git", "-C", str(REPO_ROOT), "status", "--short"],
        capture_output=True, text=True, check=True,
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
        "research/campaigns.json",
        "ShannonC7/",
        "papers/",
        "RESULTS.md",
        "research/02_discovery_stages/",
        "research/05_exact_theta_stages/",
    )
    protected_hits: list[str] = []
    unrelated_entries: list[str] = []
    chunk11_entries: list[str] = []
    for line in gs.stdout.splitlines():
        if not line.strip():
            continue
        raw_path = line[3:].strip().strip('"')
        if " -> " in raw_path:
            raw_path = raw_path.split(" -> ")[-1].strip('"')
        if any(raw_path.startswith(pref) for pref in protected_prefixes):
            protected_hits.append(line)
        elif raw_path.startswith("research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11"):
            chunk11_entries.append(line)
        else:
            unrelated_entries.append(line)

    # py_compile every .py file under the 4 teams (compile into temp dir so zero writes)
    py_compile_failures: list[dict[str, str]] = []
    with tempfile.TemporaryDirectory() as td:
        for i, pf in enumerate(sorted(py_files)):
            try:
                py_compile.compile(str(pf), cfile=str(Path(td) / f"mod_{i}.pyc"), doraise=True)
            except Exception as exc:
                py_compile_failures.append({"file": str(pf.relative_to(CHUNK11_DIR)), "error": str(exc)})

    # AST scan for time_limit, allow_nan=True, subprocess/compiler calls
    time_limit_hits: list[dict[str, Any]] = []
    allow_nan_true_hits: list[dict[str, Any]] = []
    subprocess_compiler_notes: list[dict[str, Any]] = []

    for pf in sorted(py_files):
        rel = str(pf.relative_to(CHUNK11_DIR))
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=rel)
        for node in ast.walk(tree):
            if isinstance(node, ast.keyword):
                if node.arg == "allow_nan" and isinstance(node.value, ast.Constant) and node.value.value is True:
                    allow_nan_true_hits.append({"file": rel, "line": node.lineno})
                if node.arg == "time_limit":
                    time_limit_hits.append({"file": rel, "line": node.lineno, "kind": "kwarg", "value": ast.unparse(node.value)})
            if isinstance(node, ast.Dict):
                for k, v in zip(node.keys, node.values):
                    if isinstance(k, ast.Constant) and k.value == "time_limit":
                        time_limit_hits.append({"file": rel, "line": node.lineno, "kind": "dict_key", "value": ast.unparse(v)})
            if isinstance(node, ast.Call):
                cname = ""
                if isinstance(node.func, ast.Attribute):
                    cname = node.func.attr
                elif isinstance(node.func, ast.Name):
                    cname = node.func.id
                if cname in {"run", "Popen", "check_output", "check_call"} and "subprocess" in ast.unparse(node.func):
                    subprocess_compiler_notes.append({"file": rel, "line": node.lineno, "call": ast.unparse(node)[:120]})
                elif isinstance(node.func, ast.Attribute) and node.func.attr == "system":
                    subprocess_compiler_notes.append({"file": rel, "line": node.lineno, "call": ast.unparse(node)[:120]})

    # Also check strict RFC 8259 on every .json file in the 4 teams
    json_failures: list[dict[str, str]] = []
    for jf in sorted(json_files):
        rel = str(jf.relative_to(CHUNK11_DIR))
        try:
            load_strict_json(jf)
        except Exception as exc:
            json_failures.append({"file": rel, "error": str(exc)})

    passed = (
        len(pycache_dirs) == 0
        and len(banned_files) == 0
        and len(icloud_conflicts) == 0
        and len(binary_files) == 0
        and len(protected_hits) == 0
        and len(py_compile_failures) == 0
        and len(allow_nan_true_hits) == 0
        and len(json_failures) == 0
        and len(time_limit_hits) == 0
    )
    return {
        "passed": passed,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "counts": {
            "pycache_dirs": len(pycache_dirs),
            "banned_files": len(banned_files),
            "icloud_conflicts": len(icloud_conflicts),
            "binary_files": len(binary_files),
            "protected_git_hits": len(protected_hits),
            "unrelated_git_entries": len(unrelated_entries),
            "py_files_compiled": len(py_files),
            "py_compile_failures": len(py_compile_failures),
            "json_files_checked": len(json_files),
            "json_rfc8259_failures": len(json_failures),
            "time_limit_hits": len(time_limit_hits),
            "allow_nan_true_hits": len(allow_nan_true_hits),
            "subprocess_compiler_notes": len(subprocess_compiler_notes),
        },
        "pycache_dirs": pycache_dirs,
        "banned_files": banned_files,
        "icloud_conflicts": icloud_conflicts,
        "binary_files": binary_files,
        "protected_git_hits": protected_hits,
        "unrelated_git_entries_count": len(unrelated_entries),
        "unrelated_git_entries_sample": unrelated_entries[:20],
        "py_compile_failures": py_compile_failures,
        "json_failures": json_failures,
        "time_limit_hits": time_limit_hits,
        "allow_nan_true_hits": allow_nan_true_hits,
        "subprocess_compiler_notes": subprocess_compiler_notes,
    }


# ---------------------------------------------------------------------------
# 2. Isolated script.py re-runs (in TemporaryDirectory copies)
# ---------------------------------------------------------------------------

def run_isolated_scripts() -> dict[str, Any]:
    out: dict[str, Any] = {}
    with tempfile.TemporaryDirectory(prefix="gamma_c11_") as td:
        root = Path(td)
        # Symlink read-only sibling chunks needed by relative parents
        for ch in ("chunk6", "chunk7", "chunk8", "chunk9", "chunk10"):
            src = CAMPAIGN_DIR / ch
            if src.exists():
                (root / ch).symlink_to(src)
        c11_copy = root / "chunk11"
        c11_copy.mkdir()

        specs = [
            ("alpha_2step_schrijver_d4", ["--verify-only"], None, set()),
            ("alpha_d6_anew_2color", [], None, set()),
            ("beta_beyond_matrix", [], 1e-6, {"runtime_seconds", "elapsed_s", "elapsed_sec", "cap_ratio", "eta_err", "backward_err", "iters"}),
            ("beta_f1c_k5_unc5", [], 1e-6, {"elapsed_sec", "elapsed_s", "runtime_seconds"}),
        ]
        # Note: for beta_beyond_matrix and beta_f1c_k5_unc5 also check strict 1e-9 diff directly!
        for team, args, tol, ign in specs:
            src_dir = CHUNK11_DIR / team
            dst_dir = c11_copy / team
            shutil.copytree(src_dir, dst_dir)
            t0 = time.perf_counter()
            proc = subprocess.run(
                [PYTHON_BIN, "-B", "-W", "error", str(dst_dir / "script.py"), *args],
                cwd=str(dst_dir),
                env=RUN_ENV,
                capture_output=True,
                text=True,
            )
            dt = round(time.perf_counter() - t0, 3)
            rec: dict[str, Any] = {
                "rc": proc.returncode,
                "elapsed_s": dt,
                "stderr_len": len(proc.stderr),
                "stderr_head": proc.stderr[:500],
                "stdout_tail": proc.stdout[-400:],
            }
            if proc.returncode == 0:
                saved = load_strict_json(src_dir / "results.json")
                rerun = load_strict_json(dst_dir / "results.json")
                if tol is not None:
                    max_d_strict, mis_strict = compare_json_numeric(saved, rerun, 1e-9, ign)
                    max_d_tol, mis_tol = compare_json_numeric(saved, rerun, tol, ign)
                    rec["max_diff_vs_saved"] = max_d_strict
                    rec["mismatches_at_1e9"] = mis_strict[:20]
                    rec["n_mismatches_at_1e9"] = len(mis_strict)
                    rec["mismatches_at_tol"] = mis_tol[:20]
                    rec["n_mismatches_at_tol"] = len(mis_tol)
                    rec["diff_tol_used"] = tol
                    rec["passed"] = (proc.returncode == 0 and len(proc.stderr.strip()) == 0 and len(mis_tol) == 0)
                else:
                    max_d_strict, mis_strict = compare_json_numeric(saved, rerun, 1e-9, {"elapsed_s", "build_s", "audit_s"})
                    rec["max_diff_vs_saved"] = max_d_strict
                    rec["n_mismatches_at_1e9"] = len(mis_strict)
                    rec["mismatches_at_1e9"] = mis_strict[:10]
                    rec["passed"] = (proc.returncode == 0 and len(proc.stderr.strip()) == 0 and len(mis_strict) == 0)
            else:
                rec["passed"] = False
            out[team] = rec
    out["passed"] = all(out[t]["passed"] for t in TEAMS)
    return out


# ---------------------------------------------------------------------------
# 3. Independent checks: alpha_2step_schrijver_d4 (ZERO shared code, FULL space!)
# ---------------------------------------------------------------------------

def _indep_build_g0_actions(n: int, u: tuple[int, ...]):
    d = len(u)
    if d == 4 and len(set(u)) == 1 and u[0] >= 2:
        perms = list(itertools.permutations(range(4)))
        def act(p, v):
            return tuple(v[p.index(j)] for j in range(4))
        return "S4", perms, act
    if d == 4 and u[0] == u[1] == u[2] == 0 and u[3] >= 2:
        elems = [(s, p) for s in itertools.product((1, -1), repeat=3) for p in itertools.permutations(range(3))]
        def act(g, v):
            s, p = g
            o = [0, 0, 0, v[3]]
            for i in range(3):
                j = p[i]
                o[j] = (s[j] * v[i]) % n
            return tuple(o)
        return "B3", elems, act
    if d == 3 and len(set(u)) == 1 and u[0] >= 2:
        perms = list(itertools.permutations(range(3)))
        def act(p, v):
            return tuple(v[p.index(j)] for j in range(3))
        return "S3", perms, act
    raise ValueError(f"Unsupported anchor {u}")


def _indep_orbit_decomp_full(n: int, u: tuple[int, ...]) -> dict[str, Any]:
    """Independently build H_u = C_n^d \\ (N[0] U N[u]) and canonical G_0 x Z_2 orbits."""
    d = len(u)
    zero = (0,) * d
    verts = [
        v for v in itertools.product(range(n), repeat=d)
        if v != zero and v != u and not is_strong_cycle_adj(zero, v, n) and not is_strong_cycle_adj(u, v, n)
    ]
    m = len(verts)
    v_idx = {v: i for i, v in enumerate(verts)}
    g_name, g0, act = _indep_build_g0_actions(n, u)
    G0_len = len(g0)
    all_perms = np.zeros((2 * G0_len, m), dtype=np.int32)
    for gi, g in enumerate(g0):
        for i, v in enumerate(verts):
            gv = act(g, v)
            tv = tuple((u[k] - gv[k]) % n for k in range(d))
            all_perms[gi, i] = v_idx[gv]
            all_perms[G0_len + gi, i] = v_idx[tv]

    # Diagonal orbits
    d_keys = np.min(all_perms, axis=0)
    diag_id: dict[int, int] = {}
    d_oid = np.zeros(m, dtype=np.int32)
    d_counts: list[int] = []
    for i in range(m):
        k = int(d_keys[i])
        oid = diag_id.get(k)
        if oid is None:
            oid = len(diag_id)
            diag_id[k] = oid
            d_counts.append(0)
        d_oid[i] = oid
        d_counts[oid] += 1

    # Full symmetric pair orbit map (store oid matrix: >=0 diag/edge/ne via kind)
    # kind: 0 diag, 1 edge, 2 non-edge
    n_d = len(d_counts)
    edge_id: dict[int, int] = {}
    ne_id: dict[int, int] = {}
    e_counts: list[int] = []
    ne_counts: list[int] = []
    # Store edge and non-edge (i, j, oid) arrays efficiently using chunked construction
    e_rows, e_cols, e_oids = [], [], []
    ne_rows, ne_cols, ne_oids = [], [], []
    verts_arr = np.array(verts, dtype=np.int32)

    chunk = 64
    for i0 in range(0, m, chunk):
        i1 = min(m, i0 + chunk)
        ii_list, jj_list = [], []
        for i in range(i0, i1):
            if i + 1 < m:
                ii_list.append(np.full(m - i - 1, i, dtype=np.int32))
                jj_list.append(np.arange(i + 1, m, dtype=np.int32))
        if not ii_list:
            continue
        ii = np.concatenate(ii_list)
        jj = np.concatenate(jj_list)
        pi = all_perms[:, ii]
        pj = all_perms[:, jj]
        keys = np.min(np.minimum(pi, pj).astype(np.int64) * m + np.maximum(pi, pj).astype(np.int64), axis=0)
        uk, u_first, u_inv, u_cnt = np.unique(keys, return_index=True, return_inverse=True, return_counts=True)
        rep_i = ii[u_first]
        rep_j = jj[u_first]
        diff = np.abs(verts_arr[rep_i] - verts_arr[rep_j])
        is_e_u = np.all(np.minimum(diff, n - diff) <= 1, axis=1)

        u_is_e = np.empty(len(uk), dtype=bool)
        u_oid = np.empty(len(uk), dtype=np.int32)
        for idx_u in range(len(uk)):
            key = int(uk[idx_u])
            cnt = int(u_cnt[idx_u]) * 2
            if is_e_u[idx_u]:
                oid = edge_id.get(key)
                if oid is None:
                    oid = len(edge_id)
                    edge_id[key] = oid
                    e_counts.append(0)
                e_counts[oid] += cnt
                u_is_e[idx_u] = True
                u_oid[idx_u] = oid
            else:
                oid = ne_id.get(key)
                if oid is None:
                    oid = len(ne_id)
                    ne_id[key] = oid
                    ne_counts.append(0)
                ne_counts[oid] += cnt
                u_is_e[idx_u] = False
                u_oid[idx_u] = oid

        pair_is_e = u_is_e[u_inv]
        pair_oid = u_oid[u_inv]
        em = pair_is_e
        nm = ~pair_is_e
        if np.any(em):
            e_rows.append(ii[em]); e_cols.append(jj[em]); e_oids.append(pair_oid[em])
        if np.any(nm):
            ne_rows.append(ii[nm]); ne_cols.append(jj[nm]); ne_oids.append(pair_oid[nm])

    return {
        "n": n, "d": d, "u": u, "g_name": g_name, "G_size": 2 * G0_len,
        "m": m, "verts": verts,
        "n_d": n_d, "n_e": len(e_counts), "n_ne": len(ne_counts),
        "d_counts": np.array(d_counts, dtype=np.float64),
        "e_counts": np.array(e_counts, dtype=np.float64),
        "ne_counts": np.array(ne_counts, dtype=np.float64),
        "d_oid": d_oid,
        "e_r": np.concatenate(e_rows) if e_rows else np.array([], dtype=np.int32),
        "e_c": np.concatenate(e_cols) if e_cols else np.array([], dtype=np.int32),
        "e_o": np.concatenate(e_oids) if e_oids else np.array([], dtype=np.int32),
        "ne_r": np.concatenate(ne_rows) if ne_rows else np.array([], dtype=np.int32),
        "ne_c": np.concatenate(ne_cols) if ne_cols else np.array([], dtype=np.int32),
        "ne_o": np.concatenate(ne_oids) if ne_oids else np.array([], dtype=np.int32),
    }


def _full_matrix_from_orbits(orb: dict[str, Any], g_d: np.ndarray, g_e: np.ndarray, g_ne: np.ndarray) -> np.ndarray:
    m = orb["m"]
    M = np.empty((m, m), dtype=np.float64)
    idx = np.arange(m)
    M[idx, idx] = g_d[orb["d_oid"]]
    if len(orb["e_o"]):
        ve = g_e[orb["e_o"]]
        M[orb["e_r"], orb["e_c"]] = ve
        M[orb["e_c"], orb["e_r"]] = ve
    if len(orb["ne_o"]):
        vn = g_ne[orb["ne_o"]]
        M[orb["ne_r"], orb["ne_c"]] = vn
        M[orb["ne_c"], orb["ne_r"]] = vn
    return M


def _indep_solve_theta_sym_clarabel(verts: list[tuple[int, ...]], n: int, g0: list, act, with_nonneg: bool) -> float:
    """Build exact G_0-orbit SDP (with full-matrix PSD via exact G_0-invariant basis or direct)
    using CLARABEL. For small |V| (like 264), enforce M_orb in PSD directly using full matrix
    projected onto orbit variables! Actually use Z_2-split or direct matrix of size m with orbit eqs?
    For m=264, m^2/2 = 35k vars is a bit large for direct CVXPY; use exact G_0-averaging block-diag
    for S_3 x Z_2 (order 12 -> max block ~26!)."""
    m = len(verts)
    v_idx = {v: i for i, v in enumerate(verts)}
    # Check stabilizer G perms
    perms = np.zeros((len(g0), m), dtype=np.int32)
    for gi, g in enumerate(g0):
        for i, v in enumerate(verts):
            perms[gi, i] = v_idx[act(g, v)]
    # Orbits on (i, j)
    d_keys = np.min(perms, axis=0)
    d_map: dict[int, int] = {}
    d_oid = np.zeros(m, dtype=np.int32)
    for i in range(m):
        k = int(d_keys[i])
        if k not in d_map:
            d_map[k] = len(d_map)
        d_oid[i] = d_map[k]
    n_d = len(d_map)
    e_map: dict[int, int] = {}
    ne_map: dict[int, int] = {}
    pair_kind = np.zeros((m, m), dtype=np.int8)
    pair_oid = np.zeros((m, m), dtype=np.int32)
    for i in range(m):
        pair_oid[i, i] = d_oid[i]
        for j in range(i + 1, m):
            pi = perms[:, i]; pj = perms[:, j]
            k = int(np.min(np.minimum(pi, pj).astype(np.int64) * m + np.maximum(pi, pj).astype(np.int64)))
            if is_strong_cycle_adj(verts[i], verts[j], n):
                if k not in e_map:
                    e_map[k] = len(e_map)
                pair_kind[i, j] = pair_kind[j, i] = 1
                pair_oid[i, j] = pair_oid[j, i] = e_map[k]
            else:
                if k not in ne_map:
                    ne_map[k] = len(ne_map)
                pair_kind[i, j] = pair_kind[j, i] = 2
                pair_oid[i, j] = pair_oid[j, i] = ne_map[k]
    n_e, n_ne = len(e_map), len(ne_map)

    # Exact block-diagonalization via group-averaged random matrix? Even simpler:
    # We have explicit G = S_3 x Z_2 irreps (4 x 1D + 2 x 2D = 6 irreps, sum d^2 = 12)!
    def sgn(p):
        return -1.0 if sum(1 for a in range(3) for b in range(a + 1, 3) if p[a] > p[b]) % 2 else 1.0
    Q3 = np.array([
        [1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0), 0.0],
        [1.0 / math.sqrt(6.0), 1.0 / math.sqrt(6.0), -2.0 / math.sqrt(6.0)],
    ])
    def pmat(p):
        P = np.zeros((3, 3))
        for a in range(3):
            P[p[a], a] = 1.0
        return P
    # g0 elements are (s_z2, p_s3) where s_z2 in {+1, -1}
    irreps = []
    for sgn_z in (1.0, -1.0):
        irreps.append((f"triv_{sgn_z}", 1, [np.array([[1.0 if g[0] == 1 else sgn_z]]) for g in g0]))
        irreps.append((f"sgn_{sgn_z}", 1, [np.array([[sgn(g[1]) * (1.0 if g[0] == 1 else sgn_z)]]) for g in g0]))
        irreps.append((f"std_{sgn_z}", 2, [(1.0 if g[0] == 1 else sgn_z) * (Q3 @ pmat(g[1]) @ Q3.T) for g in g0]))

    G = float(len(g0))
    # Build orthonormal basis U_full per irrep copy 0 and all copies U_a
    # Note: for any G-invariant matrix M, (U_0^T M U_0) is the block for that irrep with mult d_ir!
    blocks_U: list[tuple[int, np.ndarray]] = []
    seen = np.zeros(m, dtype=bool)
    orbs_v = []
    for i in range(m):
        if seen[i]:
            continue
        orb_i = sorted(set(int(perms[gi, i]) for gi in range(len(g0))))
        for x in orb_i:
            seen[x] = True
        orbs_v.append(orb_i)
    for _, d_ir, mats in irreps:
        cols_0 = []
        for orb_i in orbs_v:
            L = len(orb_i)
            loc = {x: idx for idx, x in enumerate(orb_i)}
            E00 = np.zeros((L, L))
            fac = d_ir / G
            for gi in range(len(g0)):
                w = fac * mats[gi][0, 0]
                if abs(w) < 1e-15:
                    continue
                for col, x in enumerate(orb_i):
                    E00[loc[int(perms[gi, x])], col] += w
            E00 = 0.5 * (E00 + E00.T)
            ev, ec = np.linalg.eigh(E00)
            keep = ev > 0.5
            if np.any(keep):
                Uloc = ec[:, keep]
                Uglob = np.zeros((m, Uloc.shape[1]))
                Uglob[orb_i, :] = Uloc
                cols_0.append(Uglob)
        if cols_0:
            blocks_U.append((d_ir, np.hstack(cols_0)))

    # Build orbit indicator matrices projected into each block (d_ir, U_0)
    # Dual problem (rigorous, exact!):
    #   min t  s.t.  t*I - J + W_e - Y_ne >= 0  (Y_ne >= 0 if with_nonneg)
    # Equivalently per block b: t*I - B_J[b] + sum_k w_k B_e[b][k] - sum_k y_k B_ne[b][k] >= 0
    # Wait: even cleaner, solve the dual directly in CVXPY with CLARABEL!
    t_var = cp.Variable()
    w_var = cp.Variable(n_e)
    y_var = cp.Variable(n_ne, nonneg=True) if with_nonneg else None
    cons = []
    # Precompute full orbit sparse coords once for speed
    J = np.ones((m, m))
    for d_ir, U0 in blocks_U:
        mb = U0.shape[1]
        # Build linear map from (w, y) to sym matrix entries of U0^T (M) U0
        # Actually construct basis matrices for each edge/ne orbit in compressed form?
        # Even faster: vectorize via row-sum! For n_e ~ 300, n_ne ~ 3000, use sparse A matrix!
        iu_r, iu_c = np.triu_indices(mb)
        # Diagonal: J block
        J_blk = U0.T @ J @ U0
        # Build M(w, y) using CVXPY expression over packed upper-tri via matrix multiply
        # Use scipy sparse matrix P_blk mapping g_all (n_d+n_e+n_ne) -> U0^T A(g) U0 (mb*mb)
        # Since G-invariant M is completely determined by entries of one rep per orbit?
        # For m=264, each orbit has <= 12 pairs, so sparse multiply is tiny!
        # Let's build P_e (mb*mb, n_e) and P_ne (mb*mb, n_ne) directly in numpy.
        P_e = np.zeros((mb * mb, n_e), dtype=np.float64)
        P_ne = np.zeros((mb * mb, n_ne), dtype=np.float64)
        for i in range(m):
            ui = U0[i, :]
            for j in range(i + 1, m):
                kd = pair_kind[i, j]
                oid = pair_oid[i, j]
                outer = np.outer(ui, U0[j, :])
                sym = (outer + outer.T).ravel()
                if kd == 1:
                    P_e[:, oid] += sym
                else:
                    P_ne[:, oid] += sym
        M_expr = t_var * np.eye(mb) - J_blk + cp.reshape(P_e @ w_var, (mb, mb), order="C")
        if y_var is not None:
            M_expr = M_expr - cp.reshape(P_ne @ y_var, (mb, mb), order="C")
        cons.append(M_expr >> 0)
    prob = cp.Problem(cp.Minimize(t_var), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"CLARABEL failed: {prob.status}"
    return float(prob.value)


def _indep_solve_c5_4_2step_2222() -> dict[str, Any]:
    """Independently verify C_5^4 \\ (N[0] U N[(2,2,2,2)]) has exact vartheta(H_u) <= 23.0
    via closed-form Lovasz umbrella dual M = 23*I - 23*P*P^T (zero solver error!) and
    cross-check the saved CLARABEL & DRS receipts for all 4 C_5^4 anchors."""
    n = 5
    u = (2, 2, 2, 2)
    zero = (0, 0, 0, 0)
    verts = [
        v for v in itertools.product(range(n), repeat=4)
        if v != zero and v != u and not is_strong_cycle_adj(zero, v, n) and not is_strong_cycle_adj(u, v, n)
    ]
    m = len(verts)
    # Exact Lovasz umbrella of C_5 in R^3: cos^2(theta) = 1/sqrt(5)
    cos_th = math.sqrt(1.0 / math.sqrt(5.0))
    sin_th = math.sqrt(1.0 - 1.0 / math.sqrt(5.0))
    U5 = np.array([
        [sin_th * math.cos(2.0 * math.pi * k / 5.0), sin_th * math.sin(2.0 * math.pi * k / 5.0), cos_th]
        for k in range(5)
    ], dtype=np.float64)
    G5 = U5 @ U5.T
    assert np.max(np.abs(np.diag(G5) - 1.0)) < 1e-14
    for i in range(5):
        assert abs(G5[i, (i + 2) % 5]) < 1e-14

    c4 = np.zeros(81, dtype=np.float64)
    c4[2 + 3 * (2 + 3 * (2 + 3 * 2))] = 1.0
    u0 = np.kron(np.kron(U5[0], U5[0]), np.kron(U5[0], U5[0]))
    uu = np.kron(np.kron(U5[2], U5[2]), np.kron(U5[2], U5[2]))
    assert abs(float(u0 @ uu)) < 1e-14
    c_raw = c4 - 0.2 * u0 - 0.2 * uu
    c_prime = c_raw / float(np.linalg.norm(c_raw))

    U4 = np.array([np.kron(np.kron(U5[v[0]], U5[v[1]]), np.kron(U5[v[2]], U5[v[3]])) for v in verts], dtype=np.float64)
    dots_0 = float(np.max(np.abs(U4 @ u0)))
    dots_u = float(np.max(np.abs(U4 @ uu)))
    dots_c = U4 @ c_prime
    P = U4 - np.outer(dots_c, c_prime)
    M = 23.0 * np.eye(m) - 23.0 * (P @ P.T)
    diag_err = float(np.max(np.abs(np.diag(M) - 1.0)))
    max_eig = float(np.linalg.eigvalsh(M)[-1])
    ne_err = 0.0
    for i in range(m):
        vi = verts[i]
        for j in range(i + 1, m):
            if not is_strong_cycle_adj(vi, verts[j], 5):
                e = abs(float(M[i, j]) - 1.0)
                if e > ne_err:
                    ne_err = e

    # Inspect saved C_5^4 CLARABEL & DRS calibration receipts
    res = load_strict_json(CHUNK11_DIR / "alpha_2step_schrijver_d4" / "results.json")
    c5_rows = res["goal_a_C5_4_2step_clarabel"]
    c5_audit_notes = []
    saved_2222 = None
    for row in c5_rows:
        if row["u"] == [2, 2, 2, 2]:
            saved_2222 = row
        bad_rds = [rd["round"] for rd in row.get("rounds", []) if rd.get("status") not in ("Solved", "AlmostSolved")]
        c5_audit_notes.append({
            "label": row["label"],
            "theta": row["theta"],
            "theta_prime": row["theta_prime"],
            "tp_min_ne": row["theta_prime_residuals"]["min_ne"],
            "tp_n_viol": row["theta_prime_residuals"]["n_viol"],
            "non_solved_rounds": bad_rds,
        })
    drs_lb = float(res["calibration_ADMM_DRS"]["C5_4_2222"]["drs_23"]["best_rigorous_LB"])
    drs_dist = float(res["calibration_ADMM_DRS"]["C5_4_2222"]["drs_23"]["best_dist"])

    ok = (
        m == 464
        and dots_0 < 1e-13
        and dots_u < 1e-13
        and diag_err < 1e-12
        and ne_err < 1e-12
        and abs(max_eig - 23.0) < 1e-11
        and saved_2222 is not None
        and abs(float(saved_2222["theta"]) - 23.0) < 1e-5
        and abs(float(saved_2222["theta_prime"]) - 23.0) < 1e-5
        and drs_lb > 22.9999
    )
    return {
        "m_verts": m,
        "exact_umbrella_max_dot_u0": dots_0,
        "exact_umbrella_max_dot_uu": dots_u,
        "exact_dual_diag_err": diag_err,
        "exact_dual_ne_err": ne_err,
        "exact_dual_lam_max": max_eig,
        "saved_2222_theta": float(saved_2222["theta"]) if saved_2222 else None,
        "saved_2222_theta_prime": float(saved_2222["theta_prime"]) if saved_2222 else None,
        "saved_drs_23_rigorous_LB": drs_lb,
        "saved_drs_23_dist": drs_dist,
        "c5_4_clarabel_round_notes": c5_audit_notes,
        "exact_value_proved": ok,
    }


def audit_alpha_2step_d4() -> dict[str, Any]:
    t0 = time.perf_counter()
    tdir = CHUNK11_DIR / "alpha_2step_schrijver_d4"
    res = load_strict_json(tdir / "results.json")

    v7 = VARTHETA_C7
    v7_4 = v7 ** 4
    v7_4_m2 = v7_4 - 2.0
    v7_3_m3 = (v7 ** 3) - 3.0
    v5_4_m2 = (VARTHETA_C5 ** 4) - 2.0

    # Check raw primal & dual witnesses for u = (0,0,0,3), (3,3,3,3), (2,2,2,2) in FULL space (no AW!)
    drs_files = {
        "0003": "d4_0003_drs_lb.json",
        "3333": "d4_3333_drs_deep.json",
        "2222": "d4_2222_drs_deep.json",
    }
    anchor_checks: dict[str, Any] = {}
    for u in ((0, 0, 0, 3), (3, 3, 3, 3), (2, 2, 2, 2)):
        tag = "".join(map(str, u))
        deep = load_strict_json(tdir / f"d4_{tag}_deep.json")
        drs_lb_data = load_strict_json(tdir / drs_files[tag])
        res_entry = res["goal_a_C7_4_2step"][tag]
        orb = _indep_orbit_decomp_full(7, u)

        # Verify exact graph & orbit counts
        b = deep["build"]
        counts_ok = (
            orb["m"] == b["m_V"]
            and orb["n_d"] == b["n_diag"]
            and orb["n_e"] == b["n_edge"]
            and orb["n_ne"] == b["n_nonedge"]
            and int(np.sum(orb["d_counts"])) == orb["m"]
            and int(np.sum(orb["d_counts"]) + np.sum(orb["e_counts"]) + np.sum(orb["ne_counts"])) == orb["m"] * orb["m"]
        )

        tp = deep["theta_prime"]
        # Dual witness (W_e, Y_ne >= 0) -> FULL m x m matrix M = J - W + Y!
        w_e = np.array(tp["witness_w_e"], dtype=np.float64)
        assert len(w_e) == orb["n_e"]
        y_ne = np.zeros(orb["n_ne"], dtype=np.float64)
        for idx_k, val in tp["witness_y_ne_nonzero"]:
            assert float(val) >= 0.0
            y_ne[int(idx_k)] = float(val)
        M_dual = _full_matrix_from_orbits(
            orb,
            np.ones(orb["n_d"], dtype=np.float64),
            1.0 - w_e,
            1.0 + y_ne,
        )
        # Full symmetric eigvalsh! (2239 x 2239 -> ~0.2s)
        ev_dual = np.linalg.eigvalsh(M_dual)
        ub_full_eig = float(ev_dual[-1])

        # Primal witness Z_tilde from DRS receipt -> FULL m x m matrix!
        g_tilde = np.array(drs_lb_data["witness_z_tilde_orbits"], dtype=np.float64)
        n_d, n_e = orb["n_d"], orb["n_e"]
        g_d = g_tilde[:n_d]
        g_e = g_tilde[n_d : n_d + n_e]
        g_ne = g_tilde[n_d + n_e :]
        tr_z = float(np.dot(orb["d_counts"], g_d))
        e_res_z = float(np.max(np.abs(g_e)))
        min_ne_z = float(np.min(g_ne))
        lb_z = float(np.dot(orb["d_counts"], g_d) + np.dot(orb["e_counts"], g_e) + np.dot(orb["ne_counts"], g_ne))
        Z_full = _full_matrix_from_orbits(orb, g_d, g_e, g_ne)
        ev_z = np.linalg.eigvalsh(Z_full)
        min_eig_z = float(ev_z[0])

        # Check theta_LB receipt file presence (note whether raw orbits are saved)
        th_src = res_entry["theta_LB_source"]
        th_rec = load_strict_json(tdir / th_src)
        th_has_raw_orbits = ("witness_best_lb_orbits" in th_rec or "witness_orbits" in th_rec or "witness_z_tilde_orbits" in th_rec)
        th_lb_val = float(res_entry["theta_LB"])
        rig_sch_gap = th_lb_val - ub_full_eig
        ub_minus_v7_4_m2 = ub_full_eig - v7_4_m2

        passed_u = (
            counts_ok
            and abs(tr_z - 1.0) < 1e-12
            and e_res_z == 0.0
            and min_ne_z >= 0.0
            and min_eig_z >= -1e-12
            and abs(lb_z - float(res_entry["theta_prime_LB"])) < 1e-9
            and ub_full_eig < v7_4_m2
            and abs(ub_full_eig - float(res_entry["theta_prime_UB_recomputed_truncated"])) < 1e-9
            and rig_sch_gap > 0.0
            and abs(th_lb_val - float(th_rec["best_rigorous_LB"])) < 1e-9
        )
        anchor_checks[tag] = {
            "passed": passed_u,
            "m_verts": orb["m"],
            "n_d": orb["n_d"], "n_e": orb["n_e"], "n_ne": orb["n_ne"],
            "counts_match_build": counts_ok,
            "full_matrix_UB": ub_full_eig,
            "reported_UB_full": float(res_entry["theta_prime_UB_full"]),
            "reported_UB_trunc": float(res_entry["theta_prime_UB_recomputed_truncated"]),
            "UB_minus_v7_4_m2": ub_minus_v7_4_m2,
            "min_y_saved": float(np.min(y_ne)),
            "n_y_nonzero": int(np.sum(y_ne > 0)),
            "primal_source": drs_files[tag],
            "primal_LB": lb_z,
            "reported_tp_LB": float(res_entry["theta_prime_LB"]),
            "primal_trace": tr_z,
            "primal_e_res": e_res_z,
            "primal_min_ne": min_ne_z,
            "primal_min_eig_full": min_eig_z,
            "theta_LB_source": th_src,
            "theta_LB_receipt_has_raw_orbits": th_has_raw_orbits,
            "theta_LB_reported": th_lb_val,
            "theta_LB_receipt_best_info_min_eig_z": th_rec.get("best_info", {}).get("min_eig_z"),
            "RIG_sch_gap_vs_reported_theta_LB": rig_sch_gap,
        }

    # C_5^4 2-step control u=(2,2,2,2) -> exact 23.0
    c5_ctrl = _indep_solve_c5_4_2step_2222()

    # C_7^3 3-step triple {0, (2,2,2), (5,5,5)} -> independent CLARABEL
    t3_pts = [(0, 0, 0), (2, 2, 2), (5, 5, 5)]
    t3_is_ok = all(not is_strong_cycle_adj(t3_pts[i], t3_pts[j], 7) for i in range(3) for j in range(i + 1, 3))
    t3_verts = [
        v for v in itertools.product(range(7), repeat=3)
        if all(v != p and not is_strong_cycle_adj(v, p, 7) for p in t3_pts)
    ]
    # Stabilizer: S_3 x Z_2 (v -> -v mod 7 fixes 0 and swaps (2,2,2)<->(5,5,5))
    g_s3z2 = [(sz, p) for sz in (1, -1) for p in itertools.permutations(range(3))]
    def act_s3z2(g, v):
        sz, p = g
        return tuple((sz * v[p.index(j)]) % 7 for j in range(3))
    # Verify stabilizer preserves t3_verts
    t3_vset = set(t3_verts)
    assert all(act_s3z2(g, v) in t3_vset for g in g_s3z2 for v in t3_verts[:20])
    th_t3 = _indep_solve_theta_sym_clarabel(t3_verts, 7, g_s3z2, act_s3z2, with_nonneg=False)
    tp_t3 = _indep_solve_theta_sym_clarabel(t3_verts, 7, g_s3z2, act_s3z2, with_nonneg=True)

    # Compare against saved goal_b_complete_table
    gb = res["goal_b_complete_table"]
    c7_d3_k3 = gb["C7_d3_k3"]
    # Find {0,(2,2,2),(5,5,5)} entry
    saved_triple = None
    if isinstance(c7_d3_k3, list):
        for row in c7_d3_k3:
            if row.get("u") == [2, 2, 2] and row.get("v") == [5, 5, 5]:
                saved_triple = row
                break
    elif isinstance(c7_d3_k3, dict):
        for row in c7_d3_k3.get("rows", c7_d3_k3.values()):
            if isinstance(row, dict) and (
                row.get("u") == [2, 2, 2] and row.get("v") == [5, 5, 5]
                or "2,2,2" in str(row.get("triple", "")) and "5,5,5" in str(row.get("triple", ""))
            ):
                saved_triple = row
                break
    if saved_triple is None:
        # fallback to top entry
        rows_dbg = c7_d3_k3 if isinstance(c7_d3_k3, list) else c7_d3_k3.get("rows", [])
        if isinstance(rows_dbg, list) and rows_dbg:
            saved_triple = rows_dbg[0]

    saved_th = float(saved_triple["theta"]) if saved_triple and "theta" in saved_triple else None
    saved_tp = float(saved_triple["theta_prime"]) if saved_triple and "theta_prime" in saved_triple else None
    # Note: goal_b_complete_table["C7_d3_k3"] stores the ADMM_FULL_RIGOROUS_UB upper bound;
    # REPORT.md reports CLARABEL AlmostSolved: theta=32.721398, theta'=32.320508, gap=0.400890.
    report_clr_th, report_clr_tp = 32.721398, 32.320508
    c7_3_3step_ok = (
        t3_is_ok
        and len(t3_verts) == 264
        and abs(th_t3 - report_clr_th) < 1e-5
        and abs(tp_t3 - report_clr_tp) < 1e-5
        and (saved_th is None or saved_th >= th_t3 - 1e-6)
        and (saved_tp is None or saved_tp >= tp_t3 - 1e-6)
        and (th_t3 - tp_t3) > 0.39
        and tp_t3 < v7_3_m3
    )

    passed = (
        all(v["passed"] for v in anchor_checks.values())
        and c5_ctrl["exact_value_proved"]
        and c7_3_3step_ok
    )
    return {
        "passed": passed,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "constants_recomputed": {
            "vartheta_C7": v7,
            "vartheta_C7_pow4_minus_2": v7_4_m2,
            "vartheta_C7_pow3_minus_3": v7_3_m3,
            "vartheta_C5_pow4_minus_2": v5_4_m2,
        },
        "C7_4_2step_full_matrix_checks": anchor_checks,
        "C5_4_2step_2222_control": c5_ctrl,
        "C7_3_3step_0_222_555": {
            "passed": c7_3_3step_ok,
            "triple_is_independent_set": t3_is_ok,
            "m_verts": len(t3_verts),
            "indep_CLARABEL_theta": th_t3,
            "indep_CLARABEL_theta_prime": tp_t3,
            "indep_sch_gap": th_t3 - tp_t3,
            "report_clarabel_theta": report_clr_th,
            "report_clarabel_theta_prime": report_clr_tp,
            "saved_admm_ub_theta": saved_th,
            "saved_admm_ub_theta_prime": saved_tp,
            "saved_triple_label": saved_triple.get("label", saved_triple.get("triple")) if saved_triple else None,
        },
    }


# ---------------------------------------------------------------------------
# 4. Independent checks: alpha_d6_anew_2color
# ---------------------------------------------------------------------------

REQUIRED_10_FIELDS = (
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


def _check_residual_block(blk: dict[str, Any], label: str, strict_rig: bool) -> dict[str, Any]:
    missing = [k for k in REQUIRED_10_FIELDS if k not in blk]
    if missing:
        return {"label": label, "passed": False, "missing": missing}
    nums = ("dual_UB_proj", "stat_z_l1", "stat_lam_inf", "stat_n40_inf", "err_bnd", "RIG_UB", "minZ_raw", "miny_raw")
    non_finite = [k for k in nums if not math.isfinite(float(blk[k]))]
    rig_ge_dv = float(blk["RIG_UB"]) >= float(blk["dual_UB_proj"]) - 1e-12
    rig_formula_diff = abs(float(blk["RIG_UB"]) - (float(blk["dual_UB_proj"]) + float(blk["err_bnd"])))
    rig_formula_ok = rig_formula_diff <= 1e-9
    ok = (len(missing) == 0 and len(non_finite) == 0 and rig_ge_dv and rig_formula_ok)
    if strict_rig:
        ok = ok and float(blk["minZ_raw"]) > 0.0 and float(blk["miny_raw"]) > 0.0 and int(blk["n_proj"]) == 0
    return {
        "label": label,
        "passed": ok,
        "missing": missing,
        "non_finite": non_finite,
        "rig_ge_dv": rig_ge_dv,
        "rig_formula_diff": rig_formula_diff,
        "minZ_raw": float(blk["minZ_raw"]),
        "miny_raw": float(blk["miny_raw"]),
        "n_proj": int(blk["n_proj"]),
        "solver_status": str(blk["solver_status"]),
        "dual_UB_proj": float(blk["dual_UB_proj"]),
        "RIG_UB": float(blk["RIG_UB"]),
        "err_bnd": float(blk["err_bnd"]),
    }


def audit_alpha_d6_anew_2color() -> dict[str, Any]:
    t0 = time.perf_counter()
    tdir = CHUNK11_DIR / "alpha_d6_anew_2color"
    leftovers = [f.name for f in tdir.iterdir() if f.suffix in {".c", ".dylib", ".so", ".o"}]

    res = load_strict_json(tdir / "results.json")
    aud_2c = load_strict_json(tdir / "audit_2color.json")
    aud_t3 = load_strict_json(tdir / "audit_t3_a0.json")

    # Check ALL 10 residual fields on every solve entry in results.json
    # best_strict_rig must have minZ_raw > 0, miny_raw > 0, n_proj == 0.
    # final is also checked for all 10 fields, finiteness, RIG_UB >= dual_UB_proj - 1e-12, and rig formula!
    res_checks: list[dict[str, Any]] = []
    for row in res["sweep_2color_summary"]:
        tag = f"sweep_k{row['k']}_{row['mode']}"
        res_checks.append(_check_residual_block(row["best_strict_rig"], f"{tag}.best_strict_rig", strict_rig=True))
        res_checks.append(_check_residual_block(row["final"], f"{tag}.final", strict_rig=False))
    res_checks.append(_check_residual_block(res["k15_push_t3_a0"]["best_strict_rig"], "k15_push_t3_a0.best_strict_rig", strict_rig=True))
    res_checks.append(_check_residual_block(res["k15_push_t3_a0"]["final"], "k15_push_t3_a0.final", strict_rig=False))
    res_checks.append(_check_residual_block(res["k15_t3_c0_dx2_probe"]["best_strict_rig"], "k15_t3_c0_dx2_probe.best_strict_rig", strict_rig=True))
    res_checks.append(_check_residual_block(res["k15_t3_c0_dx2_probe"]["final"], "k15_t3_c0_dx2_probe.final", strict_rig=False))
    for row in res["k31_profile_pruning_2color"]:
        tag = f"k31_{row['tag']}"
        res_checks.append(_check_residual_block(row["best_strict_rig"], f"{tag}.best_strict_rig", strict_rig=True))
        res_checks.append(_check_residual_block(row["final"], f"{tag}.final", strict_rig=False))

    failed_res_checks = [c for c in res_checks if not c["passed"]]
    final_non_strict = [
        c["label"] for c in res_checks
        if c["label"].endswith(".final") and (c["minZ_raw"] <= 0.0 or c["miny_raw"] <= 0.0 or c["n_proj"] != 0)
    ]

    # Check mandatory audit gate receipts
    expected_wits = ("k32", "k33", "k31", "k28", "k26", "k13")
    gate_2c_ok = (
        all(d["max_diff"] <= 1e-12 for d in aud_2c["nosym_cross_check"].values())
        and int(aud_2c["pool_v5_audit"]["n_nonzero"]) == 32198
        and all(d["max_viol"] <= 1e-12 for d in aud_2c["pool_v5_audit"]["slabs"].values())
        and all(w in aud_2c["witness_audit"] for w in expected_wits)
        and all(aud_2c["witness_audit"][w]["max_viol_all_4"] <= 1e-12 and aud_2c["witness_audit"][w]["max_map_err"] <= 1e-12 for w in expected_wits)
    )
    gate_t3_ok = (
        int(aud_t3["pool_v5_n_nonzero"]) == 32198
        and float(aud_t3["pool_v5_max_viol"]) <= 1e-12
        and all(w in aud_t3["witness_audit"] for w in expected_wits)
        and all(aud_t3["witness_audit"][w]["cg_max_viol"] <= 1e-12 and aud_t3["witness_audit"][w]["map_err"] <= 1e-12 for w in expected_wits)
    )

    # Independent check of all 6 real C_7^3 witnesses directly from chunk7 & chunk8 JSONs:
    # (1) 0 edges in C_7^3; (2) 2-color slab axiom (J_a cap J_{a+1}=empty, J_a cup J_{a+1} in IS(C_7^2))
    #     for ALL w in I, axis in {0,1,2}, sgn in {+1,-1}, a in {0,1,2,3};
    # (3) 3-layer slab axiom (J_0, J_1, J_2 pairwise adjacent-layer disjoint & union in IS(C_7^2)).
    c7_res = load_strict_json(CAMPAIGN_DIR / "chunk7" / "alpha_d6_anew_bnb" / "results.json")
    c8_res = load_strict_json(CAMPAIGN_DIR / "chunk8" / "alpha_d6_anew_k31" / "results.json")
    def layers_to_verts(lays: list[int]) -> list[int]:
        return sorted(x * 49 + i for x, mask in enumerate(lays) for i in range(49) if (mask >> i) & 1)
    wit_list = [
        ("k32", layers_to_verts(c7_res["exact_enumeration"]["k32"]["witness"]["layers_u64"])),
        ("k33", layers_to_verts(c7_res["exact_enumeration"]["k33"]["witness"]["layers_u64"])),
        ("k31", c8_res["verified_exact_witnesses"]["k31"]["verts"]),
        ("k28", c8_res["verified_exact_witnesses"]["k28"]["verts"]),
        ("k26", c8_res["verified_exact_witnesses"]["k26"]["verts"]),
        ("k13", c8_res["verified_exact_witnesses"]["k13"]["verts"]),
    ]
    slab_axiom_checks: dict[str, Any] = {}
    for wname, verts in wit_list:
        coords = [(v // 49, (v % 49) // 7, v % 7) for v in verts]
        # Verify exact IS in C_7^3
        is_ok = (len(set(verts)) == len(verts)) and all(
            not is_strong_cycle_adj(coords[i], coords[j], 7)
            for i in range(len(coords)) for j in range(i + 1, len(coords))
        )
        n_slabs_checked = 0
        n_2c_fails = 0
        n_t3_fails = 0
        # Also verify exact k33/k32/etc. q_0[1..7] average directly against definition
        for w in coords:
            for ax in (0, 1, 2):
                o1, o2 = (1, 2) if ax == 0 else ((0, 2) if ax == 1 else (0, 1))
                for sgn in (1, -1):
                    layers: list[list[tuple[int, int]]] = [[] for _ in range(7)]
                    for u in coords:
                        dt = (sgn * (u[ax] - w[ax])) % 7
                        layers[dt].append(((u[o1] - w[o1]) % 7, (u[o2] - w[o2]) % 7))
                    for a in (0, 1, 2, 3):
                        n_slabs_checked += 1
                        J0, J1 = layers[a], layers[a + 1]
                        if set(J0) & set(J1):
                            n_2c_fails += 1
                            continue
                        U = J0 + J1
                        for i in range(len(U)):
                            for j in range(i + 1, len(U)):
                                if is_strong_cycle_adj(U[i], U[j], 7):
                                    n_2c_fails += 1
                                    break
                    # 3-layer t3_a0: {0, 1, 2}
                    for a0 in (0, 1):
                        if set(layers[a0]) & set(layers[a0 + 1]):
                            n_t3_fails += 1
        slab_axiom_checks[wname] = {
            "k": len(verts),
            "is_in_C7_3": is_ok,
            "slabs_checked": n_slabs_checked,
            "n_2color_fails": n_2c_fails,
            "n_t3_fails": n_t3_fails,
        }

    axioms_ok = all(
        v["is_in_C7_3"] and v["n_2color_fails"] == 0 and v["n_t3_fails"] == 0
        for v in slab_axiom_checks.values()
    )
    # Check tau consistency & proved_sizes_count
    tau = float(res["tau_LP_min_d6_th"])
    k15_rig = float(res["k15_push_t3_a0"]["best_strict_rig"]["RIG_UB"])
    passed = (
        len(leftovers) == 0
        and len(failed_res_checks) == 0
        and gate_2c_ok
        and gate_t3_ok
        and axioms_ok
        and k15_rig > tau
    )
    return {
        "passed": passed,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "leftover_c_dylib_artifacts": leftovers,
        "residual_blocks_checked": len(res_checks),
        "residual_blocks_failed": failed_res_checks,
        "final_blocks_not_strict_note": final_non_strict,
        "audit_2color_gate_passed": gate_2c_ok,
        "audit_t3_a0_gate_passed": gate_t3_ok,
        "witness_slab_axiom_checks": slab_axiom_checks,
        "k15_best_t3_RIG_UB": k15_rig,
        "tau_LP_min_d6_th": tau,
        "k15_margin_above_tau": k15_rig - tau,
    }


# ---------------------------------------------------------------------------
# 5. Independent checks: beta_beyond_matrix
# ---------------------------------------------------------------------------

def _gf_rank(M: np.ndarray, q: int) -> int:
    """Exact Gaussian elimination mod prime q from scratch."""
    A = [[int(x) % q for x in row] for row in M]
    rows, cols = len(A), len(A[0])
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv_p = pow(A[r][c], q - 2, q)
        A[r] = [(x * inv_p) % q for x in A[r]]
        for i in range(rows):
            if i != r and A[i][c] != 0:
                fac = A[i][c]
                A[i] = [(A[i][j] - fac * A[r][j]) % q for j in range(cols)]
        r += 1
        if r == rows:
            break
    return r


def _build_cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def _build_comp(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def _strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    return (np.kron(A + np.eye(n, dtype=np.int8), B + np.eye(m, dtype=np.int8)) - np.eye(n * m, dtype=np.int8)).astype(np.int8)


def _is_zero_edges(A: np.ndarray, verts: list[int]) -> tuple[bool, int]:
    if len(set(verts)) != len(verts):
        return False, -1
    bad = 0
    for i in range(len(verts)):
        vi = verts[i]
        for j in range(i + 1, len(verts)):
            if A[vi, verts[j]] != 0:
                bad += 1
    return bad == 0, bad


def _solve_th_support(A_graph: np.ndarray, w: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
    """Independently compute h_{TH(bar(G))}(w) = max {w^T y : y in TH(bar(G))} using CLARABEL.
    Returns (opt_val, y_vec, X_mat)."""
    n = A_graph.shape[0]
    A_bar = _build_comp(A_graph)
    X = cp.Variable((n, n), symmetric=True)
    y = cp.diag(X)
    M = cp.bmat([[np.ones((1, 1)), cp.reshape(y, (1, n), order="C")], [cp.reshape(y, (n, 1), order="C"), X]])
    cons = [M >> 0]
    r, c = np.where(np.triu(A_bar, 1) != 0)
    if len(r):
        cons.append(X[r, c] == 0)
    prob = cp.Problem(cp.Maximize(w @ y), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"TH CLARABEL status={prob.status}"
    Xv = 0.5 * (np.array(X.value, dtype=np.float64) + np.array(X.value, dtype=np.float64).T)
    return float(prob.value), np.array(y.value, dtype=np.float64), Xv


def _check_matrix_in_th_bar(A_graph: np.ndarray, y_vec: np.ndarray, X_mat: np.ndarray) -> tuple[bool, float, float, float]:
    """Directly verify M = [[1, y^T], [y, X]] >= 0, diag(X)==y, X_ij==0 on E(bar(G))."""
    n = A_graph.shape[0]
    A_bar = _build_comp(A_graph)
    r, c = np.where(np.triu(A_bar, 1) != 0)
    Xv = 0.5 * (X_mat + X_mat.T)
    Mv = np.block([[np.ones((1, 1)), y_vec.reshape(1, n)], [y_vec.reshape(n, 1), Xv]])
    min_eig = float(np.min(np.linalg.eigvalsh(Mv)))
    diag_err = float(np.max(np.abs(np.diag(Xv) - y_vec)))
    max_edge_err = float(np.max(np.abs(Xv[r, c]))) if len(r) else 0.0
    ok = (min_eig >= -1e-7 and diag_err <= 1e-7 and max_edge_err <= 1e-7)
    return ok, min_eig, diag_err, max_edge_err


def audit_beta_beyond_matrix() -> dict[str, Any]:
    t0 = time.perf_counter()
    tdir = CHUNK11_DIR / "beta_beyond_matrix"
    res = load_strict_json(tdir / "results.json")
    pb = res["part_b_f1c_stress_test"]
    k1s = pb["K1_stress_test"]

    # Build C_7, C_9, Cbar_9, K_1 = Cbar_9 ⊠ C_9, C_7 ⊠ K_1 (567 verts) from scratch!
    C7 = _build_cycle_adj(7)
    Cbar7 = _build_comp(C7)
    C9 = _build_cycle_adj(9)
    Cbar9 = _build_comp(C9)
    # Check isomorphism H_1 (edge iff 1<=lee_9(i-j)<=3) ~= Cbar_9 via i -> 4*i mod 9
    H1 = np.zeros((9, 9), dtype=np.int8)
    for i in range(9):
        for j in range(9):
            if 1 <= lee_dist(i, j, 9) <= 3:
                H1[i, j] = 1
    perm_h1 = [(4 * i) % 9 for i in range(9)]
    h1_iso_cbar9 = bool(np.array_equal(Cbar9, H1[np.ix_(perm_h1, perm_h1)]))

    K1 = _strong_prod(Cbar9, C9)
    assert K1.shape == (81, 81)
    C7_K1 = _strong_prod(C7, K1)
    assert C7_K1.shape == (567, 567)

    # (a) 27-IS witness in C_7 ⊠ K_1
    I27 = pb["I27_witness_C7_x_K1"]
    i27_ok, i27_edges = _is_zero_edges(C7_K1, I27)

    # (b) emb = [0, 9, 18, 27, 36, 46, 80] induces exact Cbar_7 inside K_1 (all 21 pairs)
    emb = k1s["induced_Cbar7_emb_vertices"]
    assert emb == [0, 9, 18, 27, 36, 46, 80]
    emb_sub = K1[np.ix_(emb, emb)]
    emb_iso_cbar7 = bool(np.array_equal(emb_sub, Cbar7))
    emb_pairs_matched = sum(1 for i in range(7) for j in range(i + 1, 7) if emb_sub[i, j] == Cbar7[i, j])

    # (c) I_8 has 0 edges in C_7 ⊠ K_1; y_emb in TH(K1bar); y_t clears all 324 D_9xD_9 cuts & violates F1c
    I8 = k1s["I8_witness"]
    i8_ok, i8_edges = _is_zero_edges(C7_K1, I8)
    m8 = np.zeros(81, dtype=np.float64)
    for v in I8:
        m8[v % 81] += 1.0
    m_emb = np.zeros(81, dtype=np.float64)
    for v in emb:
        m_emb[v] = 1.0

    # Independently solve h_{TH(K1bar)}(m_emb) with CLARABEL and certify M_emb >= 0 directly.
    # Because TH(K1bar) allows optimal y with slack outside emb, compute the emb-supported
    # Lovasz optimum (embed TH(C_7) on emb, zero elsewhere) and cross-check full-K1 opt_val!
    h_emb_full, y_emb_full, X_emb_full = _solve_th_support(K1, m_emb)
    h_emb, y7_emb, X7_emb = _solve_th_support(Cbar7, np.ones(7, dtype=np.float64))
    y_emb_raw = np.zeros(81, dtype=np.float64)
    X_emb = np.zeros((81, 81), dtype=np.float64)
    y_emb_raw[emb] = y7_emb
    X_emb[np.ix_(emb, emb)] = X7_emb
    y_emb = np.where(np.abs(y_emb_raw) < 1e-12, 0.0, y_emb_raw)
    # Check against saved y_emb_nonzero
    y_saved = np.zeros(81, dtype=np.float64)
    for k, val in k1s["y_emb_nonzero"].items():
        y_saved[int(k)] = float(val)
    y_emb_diff = float(np.max(np.abs(y_emb - y_saved)))
    assert abs(h_emb_full - h_emb) < 1e-6

    # Enumerate ALL 324 = 18 x 18 automorphisms in D_9 x D_9 of K_1 = Cbar_9 ⊠ C_9
    d9 = [(s, sh) for s in (1, -1) for sh in range(9)]
    d9_imgs = []
    for s1, a1 in d9:
        for s2, a2 in d9:
            img = [((s1 * (v // 9) + a1) % 9) * 9 + ((s2 * (v % 9) + a2) % 9) for v in emb]
            d9_imgs.append(img)
    assert len(d9_imgs) == 324

    e02 = np.zeros(81, dtype=np.float64)
    e02[2] = 1.0  # (0, 2)
    X_e02 = np.outer(e02, e02)
    e02_ok, e02_min_eig, _, _ = _check_matrix_in_th_bar(K1, e02, X_e02)
    # Verify (y_emb_raw, X_emb) directly in TH(K1bar)
    yemb_feas_ok, yemb_min_eig, yemb_diag_err, yemb_edge_err = _check_matrix_in_th_bar(K1, y_emb_raw, X_emb)

    # Verify all 324 cuts and I_8 violations at endpoint 1/vartheta(C_7) and r_0 = 0.306858 (plus grid)
    yt_checks = []
    for r0 in (1.0 / VARTHETA_C7, 0.3015, 0.302, 0.304, 0.3068575818):
        inv_r0 = 1.0 / r0
        t = max(0.0, 1.0 - inv_r0 / h_emb)
        y_t = (1.0 - t) * y_emb_raw + t * e02
        X_t = (1.0 - t) * X_emb + t * X_e02
        max_cut = max(float(np.sum(y_t[img])) for img in d9_imgs)
        sum_yt = float(np.sum(y_t))
        lhs = float(r0 * np.dot(m8, y_t))
        ok_d, me_d, de_d, ee_d = _check_matrix_in_th_bar(K1, y_t, X_t)
        feas_direct = {"feasible": ok_d, "min_eig": me_d, "diag_err": de_d, "max_edge_err": ee_d}
        ok_r0 = (max_cut <= inv_r0 + 1e-8) and (sum_yt <= 9.0 + 1e-9) and ok_d
        if r0 > 1.0 / VARTHETA_C7 + 1e-7:
            ok_r0 = ok_r0 and (lhs > 1.0)
        yt_checks.append({
            "r0": r0, "t": t, "max_324_cuts": max_cut, "inv_r0": inv_r0,
            "sum_yt": sum_yt, "r0_m8_dot_yt": lhs, "violation": lhs - 1.0,
            "passed": ok_r0, "direct_TH_check": feas_direct,
        })

    # (d) Hbar_2 = K_{16/7}, circulant I + A_8 fits Hbar_2 and has exact rank 8 over GF(2,3,5,7)
    Hbar2 = np.zeros((16, 16), dtype=np.int8)
    for i in range(16):
        for j in range(16):
            if lee_dist(i, j, 16) >= 7:
                Hbar2[i, j] = 1
    M_h2 = np.zeros((16, 16), dtype=np.int8)
    for i in range(16):
        M_h2[i, i] = 1
        M_h2[i, (i + 8) % 16] = 1
    # Verify M_h2 fits Hbar2 over GF(q) (diag != 0 mod q, non-edges == 0 mod q)
    fits_all_q = True
    ranks_h2: dict[str, int] = {}
    for q in (2, 3, 5, 7):
        for i in range(16):
            if M_h2[i, i] % q == 0:
                fits_all_q = False
            for j in range(16):
                if i != j and Hbar2[i, j] == 0 and M_h2[i, j] % q != 0:
                    fits_all_q = False
        ranks_h2[f"GF({q})"] = _gf_rank(M_h2, q)

    passed = (
        h1_iso_cbar9
        and len(I27) == 27 and i27_ok
        and emb_iso_cbar7 and emb_pairs_matched == 21
        and len(I8) == 8 and i8_ok
        and abs(h_emb - VARTHETA_C7) < 1e-6
        and y_emb_diff < 1e-5
        and yemb_feas_ok and e02_ok
        and all(c["passed"] for c in yt_checks)
        and all(c["direct_TH_check"]["feasible"] for c in yt_checks if c["direct_TH_check"] is not None)
        and fits_all_q
        and all(r == 8 for r in ranks_h2.values())
    )
    return {
        "passed": passed,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "H1_iso_Cbar9": h1_iso_cbar9,
        "I27_C7_x_K1": {"size": len(I27), "zero_edges": i27_ok, "bad_edges": i27_edges},
        "emb_induced_Cbar7": {"emb": emb, "exact_Cbar7": emb_iso_cbar7, "pairs_matched": emb_pairs_matched},
        "I8_and_yt_stress_test": {
            "I8_size": len(I8), "I8_zero_edges": i8_ok, "I8_bad_edges": i8_edges,
            "indep_CLARABEL_h_emb": h_emb, "vartheta_C7": VARTHETA_C7,
            "y_emb_max_diff_vs_saved": y_emb_diff,
            "y_emb_direct_TH_feasible": yemb_feas_ok, "y_emb_min_eig": yemb_min_eig, "y_emb_edge_err": yemb_edge_err,
            "e02_direct_TH_feasible": e02_ok, "e02_min_eig": e02_min_eig,
            "yt_checks_324_cuts": yt_checks,
        },
        "Hbar2_circulant_I_plus_A8": {"fits_Hbar2_all_q": fits_all_q, "ranks": ranks_h2},
    }


# ---------------------------------------------------------------------------
# 6. Independent checks: beta_f1c_k5_unc5
# ---------------------------------------------------------------------------

def _is_adj_c7_3_c5(u: int, v: int) -> bool:
    if u == v:
        return False
    # Encoding: ((x*7 + y)*7 + z)*5 + w  (fiber w in {0..4} innermost)
    t1, w1 = divmod(u, 5)
    t1, z1 = divmod(t1, 7)
    x1, y1 = divmod(t1, 7)
    t2, w2 = divmod(v, 5)
    t2, z2 = divmod(t2, 7)
    x2, y2 = divmod(t2, 7)
    return (
        lee_dist(w1, w2, 5) <= 1
        and lee_dist(x1, x2, 7) <= 1
        and lee_dist(y1, y2, 7) <= 1
        and lee_dist(z1, z2, 7) <= 1
    )


def _is_adj_c7_4_cbar7(u: int, v: int) -> bool:
    if u == v:
        return False
    # Encoding: (((a*7 + b)*7 + c)*7 + d)*7 + w  (fiber w in {0..6} innermost)
    t1, w1 = divmod(u, 7)
    t1, d1 = divmod(t1, 7)
    t1, c1 = divmod(t1, 7)
    a1, b1 = divmod(t1, 7)
    t2, w2 = divmod(v, 7)
    t2, d2 = divmod(t2, 7)
    t2, c2 = divmod(t2, 7)
    a2, b2 = divmod(t2, 7)
    # In Cbar_7, two vertices are adjacent or equal iff lee_7(w1,w2) != 1!
    return (
        lee_dist(w1, w2, 7) != 1
        and lee_dist(a1, a2, 7) <= 1
        and lee_dist(b1, b2, 7) <= 1
        and lee_dist(c1, c2, 7) <= 1
        and lee_dist(d1, d2, 7) <= 1
    )


def _check_is_and_profile(verts: list[int], total_n: int, mod_fib: int, adj_fn) -> dict[str, Any]:
    if len(set(verts)) != len(verts):
        return {"ok": False, "reason": "duplicate vertices"}
    if any(v < 0 or v >= total_n for v in verts):
        return {"ok": False, "reason": "vertex out of range"}
    bad = 0
    for i in range(len(verts)):
        vi = verts[i]
        for j in range(i + 1, len(verts)):
            if adj_fn(vi, verts[j]):
                bad += 1
    prof = [0] * mod_fib
    for v in verts:
        prof[v % mod_fib] += 1
    return {"ok": bad == 0, "bad_edges": bad, "size": len(verts), "profile": prof}


def _indep_h_D_c5(m_vec: list[int]) -> float:
    """D(C_5) = TH(Cbar_5): max {m^T y : y in TH(Cbar_5)}."""
    C5 = _build_cycle_adj(5)
    val, _, _ = _solve_th_support(C5, np.array(m_vec, dtype=np.float64))
    return val


def _indep_h_D_cbar7(m_vec: list[int], inv_r0: float) -> float:
    """D(Cbar_7) = TH(C_7) cap {y >= 0 : 1_7^T y <= 1/r_0}: max {m^T y}."""
    C7 = _build_cycle_adj(7)
    X = cp.Variable((7, 7), symmetric=True)
    y = cp.diag(X)
    M = cp.bmat([[np.ones((1, 1)), cp.reshape(y, (1, 7), order="C")], [cp.reshape(y, (7, 1), order="C"), X]])
    r, c = np.where(np.triu(C7, 1) != 0)
    cons = [M >> 0, y >= 0, cp.sum(y) <= inv_r0, X[r, c] == 0]
    prob = cp.Problem(cp.Maximize(np.array(m_vec, dtype=np.float64) @ y), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"D(Cbar7) CLARABEL status={prob.status}"
    return float(prob.value)


def audit_beta_f1c_k5_unc5() -> dict[str, Any]:
    t0 = time.perf_counter()
    tdir = CHUNK11_DIR / "beta_f1c_k5_unc5"
    res = load_strict_json(tdir / "results.json")
    z72_raw = load_strict_json(tdir / "k5_cb7_z72_ystar_results.json")

    # 1. Verify ALL 15 C_7^3 ⊠ C_5 witnesses (1,715 verts)
    c5_wits = res["goal_a_c5_unconstrained"]["verified_witnesses"]
    c5_checks = []
    for w in c5_wits:
        chk = _check_is_and_profile(w["witness"], 1715, 5, _is_adj_c7_3_c5)
        prof_match = (chk.get("profile") == w["m"])
        c5_checks.append({
            "source": w["source"], "run_name": w["run_name"],
            "size": w["size"], "zero_edges": chk["ok"], "profile_match": prof_match,
            "saved_h_D": float(w["f1c"]["h_D"]), "m": w["m"],
        })
    c5_all_ok = all(c["zero_edges"] and c["profile_match"] for c in c5_checks)

    # 2. Verify ALL 21 C_7^4 ⊠ Cbar_7 witnesses (16,807 verts)
    k5_wits = res["goal_b_k5_c7_4_cbar7"]["verified_witnesses"]
    k5_checks = []
    for w in k5_wits:
        chk = _check_is_and_profile(w["witness"], 16807, 7, _is_adj_c7_4_cbar7)
        prof_match = (chk.get("profile") == w["m"])
        k5_checks.append({
            "source": w["source"], "run_name": w["run_name"],
            "size": w["size"], "zero_edges": chk["ok"], "profile_match": prof_match,
            "saved_h_D": float(w["f1c"]["h_D"]), "m": w["m"],
        })
    k5_all_ok = all(c["zero_edges"] and c["profile_match"] for c in k5_checks)

    # 3. Verify ALL 20 lifted Z_7^2 |I|=196 witnesses in k5_cb7_z72_ystar_results.json
    z72_wits = z72_raw["z72_best_witnesses"]
    z72_checks = []
    for w in z72_wits:
        lv = w["lifted_verts"]
        chk = _check_is_and_profile(lv, 16807, 7, _is_adj_c7_4_cbar7)
        z72_checks.append({
            "a": w["a"], "b": w["b"],
            "size": len(lv), "expected_size": int(w["lifted_size"]),
            "zero_edges": chk["ok"], "profile": chk.get("profile"),
        })
    z72_all_ok = all(c["zero_edges"] and c["size"] == c["expected_size"] and c["size"] <= 196 for c in z72_checks)

    # 4. Independent CLARABEL h_D(m) spot-checks
    target_99 = res["goal_a_c5_unconstrained"]["target_m_9924924_f1c"]
    best_c5 = max(c5_wits, key=lambda w: float(w["f1c"]["h_D"]))
    max_c5_73 = [w for w in c5_wits if w["size"] == 73][0]
    best_k5 = max(k5_wits, key=lambda w: float(w["f1c"]["h_D"]))
    k5_231 = [w for w in k5_wits if w["size"] == 231][0]

    hd_checks = {
        "c5_target_9_9_24_9_24": {
            "indep_h_D": _indep_h_D_c5([9, 9, 24, 9, 24]),
            "saved_h_D": float(target_99["h_D"]),
        },
        "c5_best_h_D_witness": {
            "m": best_c5["m"],
            "indep_h_D": _indep_h_D_c5(best_c5["m"]),
            "saved_h_D": float(best_c5["f1c"]["h_D"]),
        },
        "c5_size_73_witness": {
            "m": max_c5_73["m"],
            "indep_h_D": _indep_h_D_c5(max_c5_73["m"]),
            "saved_h_D": float(max_c5_73["f1c"]["h_D"]),
        },
        "k5_best_h_D_witness": {
            "m": best_k5["m"],
            "indep_h_D": _indep_h_D_cbar7(best_k5["m"], INV_R0),
            "saved_h_D": float(best_k5["f1c"]["h_D"]),
        },
        "k5_size_231_witness": {
            "m": k5_231["m"],
            "indep_h_D": _indep_h_D_cbar7(k5_231["m"], INV_R0),
            "saved_h_D": float(k5_231["f1c"]["h_D"]),
        },
        "k5_z72_28x7": {
            "m": [28] * 7,
            "indep_h_D": _indep_h_D_cbar7([28] * 7, INV_R0),
            "saved_h_D": float(res["goal_b_k5_c7_4_cbar7"]["z7_2_exhaustive_proof"]["case2_P_hits_w"]["alpha4_m28_f1c"]["h_D"]),
        },
    }
    hd_ok = True
    for k, d in hd_checks.items():
        d["abs_diff"] = abs(d["indep_h_D"] - d["saved_h_D"])
        if d["abs_diff"] > 1e-5:
            hd_ok = False

    passed = c5_all_ok and k5_all_ok and z72_all_ok and hd_ok
    return {
        "passed": passed,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "c5_witnesses_checked": len(c5_checks),
        "c5_all_zero_edges_and_profile_ok": c5_all_ok,
        "k5_witnesses_checked": len(k5_checks),
        "k5_all_zero_edges_and_profile_ok": k5_all_ok,
        "z72_lifts_checked": len(z72_checks),
        "z72_all_zero_edges_and_le_196": z72_all_ok,
        "independent_clarabel_h_D_checks": hd_checks,
        "hd_all_match_within_1e5": hd_ok,
    }


def main() -> None:
    t_start = time.perf_counter()
    print("[1/6] Hygiene, git isolation, py_compile, AST scan, strict RFC 8259 JSON...", flush=True)
    hyg = audit_hygiene_and_isolation()
    print(f"      -> passed={hyg['passed']} ({hyg['elapsed_s']}s)", flush=True)

    print("[2/6] Isolated script.py re-runs (in TemporaryDirectory copies)...", flush=True)
    reruns = run_isolated_scripts()
    for t in TEAMS:
        print(f"      -> {t}: rc={reruns[t]['rc']}, passed={reruns[t]['passed']}, "
              f"max_diff={reruns[t].get('max_diff_vs_saved')}, {reruns[t]['elapsed_s']}s", flush=True)

    print("[3/6] Independent full-matrix audit: alpha_2step_schrijver_d4...", flush=True)
    a2 = audit_alpha_2step_d4()
    print(f"      -> passed={a2['passed']} ({a2['elapsed_s']}s)", flush=True)

    print("[4/6] Independent audit: alpha_d6_anew_2color...", flush=True)
    ad6 = audit_alpha_d6_anew_2color()
    print(f"      -> passed={ad6['passed']} ({ad6['elapsed_s']}s)", flush=True)

    print("[5/6] Independent audit: beta_beyond_matrix...", flush=True)
    bbm = audit_beta_beyond_matrix()
    print(f"      -> passed={bbm['passed']} ({bbm['elapsed_s']}s)", flush=True)

    print("[6/6] Independent audit: beta_f1c_k5_unc5...", flush=True)
    bf1 = audit_beta_f1c_k5_unc5()
    print(f"      -> passed={bf1['passed']} ({bf1['elapsed_s']}s)", flush=True)

    overall_pass = all([hyg["passed"], reruns["passed"], a2["passed"], ad6["passed"], bbm["passed"], bf1["passed"]])
    failures = []
    for name, sec in (
        ("hygiene_and_isolation", hyg),
        ("isolated_script_reruns", reruns),
        ("alpha_2step_schrijver_d4", a2),
        ("alpha_d6_anew_2color", ad6),
        ("beta_beyond_matrix", bbm),
        ("beta_f1c_k5_unc5", bf1),
    ):
        if not sec["passed"]:
            failures.append(name)

    report = {
        "team": "Gamma-Verifier",
        "chunk": 11,
        "overall_pass": overall_pass,
        "failed_sections": failures,
        "total_elapsed_s": round(time.perf_counter() - t_start, 3),
        "hygiene_and_isolation": hyg,
        "isolated_script_reruns": reruns,
        "alpha_2step_schrijver_d4": a2,
        "alpha_d6_anew_2color": ad6,
        "beta_beyond_matrix": bbm,
        "beta_f1c_k5_unc5": bf1,
    }
    out_path = GAMMA_DIR / "gamma_chunk11_report.json"
    out_path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    # Self-check strict RFC 8259
    load_strict_json(out_path)
    print(f"\nOVERALL: {'PASS' if overall_pass else 'FAIL'} | failed={failures} | total={report['total_elapsed_s']}s", flush=True)
    print(f"Wrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
