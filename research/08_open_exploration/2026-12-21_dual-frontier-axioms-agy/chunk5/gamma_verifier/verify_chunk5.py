#!/usr/bin/env python3
"""Team Gamma-Verifier: Zero-shared-code verification of Chunk 5.

Writes ONLY inside chunk5/gamma_verifier/. Never imports from any team script.
"""
from __future__ import annotations

import ast
import hashlib
import itertools
import json
import math
import pathlib
import re
import subprocess
import sys
import tempfile
import time
import warnings
from collections import Counter
from fractions import Fraction
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import brentq

ROOT = pathlib.Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
BASE = ROOT / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy"
C5 = BASE / "chunk5"
OUT_DIR = C5 / "gamma_verifier"
REPORT_PATH = OUT_DIR / "gamma_chunk5_report.json"

PYTHON_BIN = "/opt/homebrew/opt/python@3.15/bin/python3"
SEED_D4 = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
SEED_D5 = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
C4_DIR = BASE / "chunk4/alpha_3d_integral_a1"

TEAM_DIRS = [
    "alpha_global_b0_b2",
    "alpha_d6_exact",
    "beta_nonentrywise",
    "beta_f1c_k4",
]

# Constants derived independently from first principles
S_C7 = 2.0 * math.cos(math.pi / 7.0)
COS_PI7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * COS_PI7 / (1.0 + COS_PI7)
ALPHA1 = THETA_C7 / 7.0
GAMMA = (5.0 - THETA_C7) / 2.0
THETA_CBAR7 = 7.0 / THETA_C7
R0_LB = 0.306858


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def snapshot_team_hashes() -> dict[str, str]:
    out: dict[str, str] = {}
    for td in TEAM_DIRS:
        d = C5 / td
        for p in sorted(d.rglob("*")):
            if p.is_file():
                out[str(p.relative_to(C5))] = sha256_file(p)
    return out


def is_binary_exec(path: pathlib.Path) -> str | None:
    try:
        with path.open("rb") as f:
            magic = f.read(4)
    except OSError:
        return None
    if magic == b"\x7fELF":
        return "ELF"
    if magic in (
        b"\xfe\xed\xfa\xce",
        b"\xce\xfa\xed\xfe",
        b"\xfe\xed\xfa\xcf",
        b"\xcf\xfa\xed\xfe",
        b"\xca\xfe\xba\xbe",
        b"\xbe\xba\xfe\xca",
    ):
        return "Mach-O"
    return None


# =============================================================================
# 1. Inventory, AST, compile -W error, JSON/NPZ, Hygiene
# =============================================================================
def check_inventory_and_hygiene() -> dict[str, Any]:
    py_files = sorted(p for td in TEAM_DIRS for p in (C5 / td).rglob("*.py"))
    json_files = sorted(p for td in TEAM_DIRS for p in (C5 / td).rglob("*.json"))
    npz_files = sorted(p for td in TEAM_DIRS for p in (C5 / td).rglob("*.npz"))
    cpp_files = sorted(p for td in TEAM_DIRS for p in (C5 / td).rglob("*.cpp"))

    # Stray __pycache__ and binaries anywhere under chunk5/
    pycache_dirs = sorted(str(p.relative_to(C5)) for p in C5.rglob("__pycache__"))
    binaries: list[dict[str, str]] = []
    for p in sorted(C5.rglob("*")):
        if p.is_file():
            kind = is_binary_exec(p)
            if kind is not None:
                binaries.append({"file": str(p.relative_to(C5)), "kind": kind})

    # AST + compile + forbidden pattern scan on every .py file
    py_checks: list[dict[str, Any]] = []
    all_py_ok = True
    for p in py_files:
        rel = str(p.relative_to(C5))
        src = p.read_text(encoding="utf-8")
        entry: dict[str, Any] = {"file": rel, "lines": src.count("\n") + 1}
        try:
            tree = ast.parse(src, filename=str(p))
            compile(src, str(p), "exec")
            entry["ast_compile_ok"] = True
        except Exception as e:
            entry["ast_compile_ok"] = False
            entry["error"] = repr(e)
            all_py_ok = False
            py_checks.append(entry)
            continue

        # Check silent bare except / except Exception: pass
        silent_excepts: list[int] = []
        for node in ast.walk(tree):
            if isinstance(node, ast.ExceptHandler):
                body_is_pass = len(node.body) == 1 and isinstance(node.body[0], ast.Pass)
                is_bare = node.type is None
                if is_bare or body_is_pass:
                    silent_excepts.append(node.lineno)

        # Regex scans (informational + flagged)
        cuda_hits: list[dict[str, Any]] = []
        write_outside_hits: list[dict[str, Any]] = []
        for ln, line in enumerate(src.splitlines(), 1):
            if re.search(r"\bcuda\b", line, re.IGNORECASE) and not re.search(r"CUDA_VISIBLE_DEVICES", line):
                cuda_hits.append({"line": ln, "text": line.strip()[:120]})
            if re.search(r"(\.write_text\(|\.write_bytes\(|open\([^)]*['\"]w['\"]|np\.save)", line):
                if any(tok in line for tok in ["chunk1", "chunk2", "chunk3", "chunk4", "ShannonC7", "RESULTS.md", "papers/", "campaigns.json"]):
                    write_outside_hits.append({"line": ln, "text": line.strip()[:120]})

        entry["silent_excepts"] = silent_excepts
        entry["cuda_hits"] = cuda_hits
        entry["write_outside_hits"] = write_outside_hits
        if silent_excepts or cuda_hits or write_outside_hits:
            all_py_ok = False
        py_checks.append(entry)

    # JSON NaN/Inf scan
    def scan_nonfinite(obj: Any, path: str, hits: list[str]) -> None:
        if isinstance(obj, float):
            if not math.isfinite(obj):
                hits.append(f"{path}={obj}")
        elif isinstance(obj, dict):
            for k, v in obj.items():
                scan_nonfinite(v, f"{path}.{k}", hits)
        elif isinstance(obj, list):
            for i, v in enumerate(obj):
                scan_nonfinite(v, f"{path}[{i}]", hits)

    json_checks: list[dict[str, Any]] = []
    all_json_ok = True
    for p in json_files:
        rel = str(p.relative_to(C5))
        hits: list[str] = []
        try:
            def bad_const(s: str) -> Any:
                raise ValueError(f"Non-standard JSON constant: {s}")
            data = json.loads(p.read_text(encoding="utf-8"), parse_constant=bad_const)
            scan_nonfinite(data, "$", hits)
            ok = len(hits) == 0
        except Exception as e:
            ok = False
            hits.append(repr(e))
        if not ok:
            all_json_ok = False
        json_checks.append({"file": rel, "ok": ok, "nonfinite_hits": hits[:10]})

    # NPZ allow_pickle=False & NaN/Inf scan
    npz_checks: list[dict[str, Any]] = []
    all_npz_ok = True
    for p in npz_files:
        rel = str(p.relative_to(C5))
        info: dict[str, Any] = {"file": rel, "arrays": {}}
        ok = True
        try:
            with np.load(p, allow_pickle=False) as z:
                for k in z.files:
                    arr = z[k]
                    nf = int(np.sum(~np.isfinite(arr))) if np.issubdtype(arr.dtype, np.floating) else 0
                    info["arrays"][k] = {"shape": list(arr.shape), "dtype": str(arr.dtype), "nonfinite": nf}
                    if nf > 0:
                        ok = False
        except Exception as e:
            ok = False
            info["error"] = repr(e)
        info["ok"] = ok
        if not ok:
            all_npz_ok = False
        npz_checks.append(info)

    passed = all_py_ok and all_json_ok and all_npz_ok and (len(pycache_dirs) == 0) and (len(binaries) == 0)
    return {
        "status": "PASS" if passed else "FAIL",
        "counts": {
            "py": len(py_files),
            "json": len(json_files),
            "npz": len(npz_files),
            "cpp": len(cpp_files),
            "pycache_dirs": len(pycache_dirs),
            "binaries": len(binaries),
        },
        "pycache_dirs": pycache_dirs,
        "binaries": binaries,
        "py_checks": py_checks,
        "json_checks": json_checks,
        "npz_checks": npz_checks,
    }


# =============================================================================
# 2. Fresh Isolated Reruns of the 3 Fast Python Scripts
# =============================================================================
def compare_numeric_trees(a: Any, b: Any, path: str = "$", tol: float = 1e-12) -> dict[str, Any]:
    max_diff = 0.0
    mismatches: list[dict[str, Any]] = []
    exact_zero_count = 0
    numeric_count = 0

    def walk(x: Any, y: Any, p: str) -> None:
        nonlocal max_diff, exact_zero_count, numeric_count
        if isinstance(x, bool) or isinstance(y, bool):
            if x != y:
                mismatches.append({"path": p, "orig": x, "rerun": y})
            return
        if isinstance(x, (int, float)) and isinstance(y, (int, float)):
            if re.search(r"(elapsed|time|_s$|_sec$)", p):
                return
            numeric_count += 1
            d = abs(float(x) - float(y))
            if d == 0.0:
                exact_zero_count += 1
            if d > max_diff:
                max_diff = d
            if d > tol:
                mismatches.append({"path": p, "orig": x, "rerun": y, "abs_diff": d})
            return
        if type(x) is not type(y):
            mismatches.append({"path": p, "orig_type": type(x).__name__, "rerun_type": type(y).__name__})
            return
        if isinstance(x, dict):
            if set(x.keys()) != set(y.keys()):
                mismatches.append({"path": p, "only_orig": sorted(set(x) - set(y)), "only_rerun": sorted(set(y) - set(x))})
                return
            for k in x:
                walk(x[k], y[k], f"{p}.{k}")
        elif isinstance(x, list):
            if len(x) != len(y):
                mismatches.append({"path": p, "len_orig": len(x), "len_rerun": len(y)})
                return
            for i, (xi, yi) in enumerate(zip(x, y)):
                walk(xi, yi, f"{p}[{i}]")
        else:
            if x != y:
                mismatches.append({"path": p, "orig": str(x)[:80], "rerun": str(y)[:80]})

    walk(a, b, path)
    return {
        "numeric_fields": numeric_count,
        "exact_zero_diff_fields": exact_zero_count,
        "max_abs_diff": max_diff,
        "mismatches_over_tol": mismatches[:20],
        "n_mismatches_over_tol": len(mismatches),
    }


def run_isolated_reruns() -> dict[str, Any]:
    targets = [
        ("alpha_global_b0_b2", C5 / "alpha_global_b0_b2/script.py", C5 / "alpha_global_b0_b2/results.json", 1e-12),
        ("beta_nonentrywise", C5 / "beta_nonentrywise/script.py", C5 / "beta_nonentrywise/results.json", 1e-6),
        ("beta_f1c_k4", C5 / "beta_f1c_k4/script.py", C5 / "beta_f1c_k4/results.json", 1e-6),
    ]
    results: dict[str, Any] = {}
    all_pass = True

    with tempfile.TemporaryDirectory(prefix="gamma_rerun_", dir=str(OUT_DIR)) as tmpdir:
        tmp = pathlib.Path(tmpdir)
        for name, script_path, orig_json_path, tol in targets:
            out_redir = tmp / f"{name}_results.json"
            runner = (
                "import builtins, pathlib, runpy, sys\n"
                f"TARGET = pathlib.Path({str(orig_json_path)!r}).resolve()\n"
                f"REDIR = pathlib.Path({str(out_redir)!r}).resolve()\n"
                "_orig_write_text = pathlib.Path.write_text\n"
                "def _patched_write_text(self, data, *args, **kwargs):\n"
                "    if self.resolve() == TARGET:\n"
                "        return _orig_write_text(REDIR, data, *args, **kwargs)\n"
                "    raise RuntimeError(f'Blocked write to {self}')\n"
                "pathlib.Path.write_text = _patched_write_text\n"
                "_orig_open = builtins.open\n"
                "def _patched_open(file, mode='r', *args, **kwargs):\n"
                "    if any(m in mode for m in ('w', 'a', 'x', '+')):\n"
                "        p = pathlib.Path(file).resolve()\n"
                "        if p == TARGET:\n"
                "            return _orig_open(REDIR, mode, *args, **kwargs)\n"
                "        raise RuntimeError(f'Blocked open({file!r}, {mode!r})')\n"
                "    return _orig_open(file, mode, *args, **kwargs)\n"
                "builtins.open = _patched_open\n"
                f"sys.argv = [{str(script_path)!r}]\n"
                f"runpy.run_path({str(script_path)!r}, run_name='__main__')\n"
            )
            env = {
                "PATH": "/opt/homebrew/bin:/usr/bin:/bin:/usr/sbin:/sbin",
                "HOME": str(pathlib.Path.home()),
                "CUDA_VISIBLE_DEVICES": "",
                "PYTHONDONTWRITEBYTECODE": "1",
                "OMP_NUM_THREADS": "4",
                "TMPDIR": str(tmp),
            }
            t0 = time.perf_counter()
            proc = subprocess.run(
                [PYTHON_BIN, "-B", "-W", "error", "-c", runner],
                cwd=str(script_path.parent),
                env=env,
                capture_output=True,
                text=True,
            )
            dt = time.perf_counter() - t0
            entry: dict[str, Any] = {
                "rc": proc.returncode,
                "elapsed_s": round(dt, 3),
                "stdout_len": len(proc.stdout),
                "stderr_len": len(proc.stderr),
                "stderr_preview": proc.stderr[:500] if proc.stderr else "",
                "tol": tol,
            }
            if proc.returncode == 0 and proc.stderr == "" and out_redir.exists():
                orig_data = json.loads(orig_json_path.read_text(encoding="utf-8"))
                rerun_data = json.loads(out_redir.read_text(encoding="utf-8"))
                cmp_res = compare_numeric_trees(orig_data, rerun_data, tol=tol)
                entry["comparison"] = cmp_res
                ok = cmp_res["n_mismatches_over_tol"] == 0
                entry["status"] = "PASS" if ok else "FAIL"
            else:
                entry["status"] = "FAIL"
                ok = False
            if not ok:
                all_pass = False
            results[name] = entry

    return {"status": "PASS" if all_pass else "FAIL", "runs": results}


# =============================================================================
# 3A. Zero-Shared-Code Check: Alpha-Global-B0-B2-Law
# =============================================================================
def load_code_pts(path: pathlib.Path) -> np.ndarray:
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if s and not s.startswith("#"):
            rows.append([int(x) for x in s.split()])
    return np.array(rows, dtype=np.int64)


def verify_c7_is_pts(pts: np.ndarray) -> bool:
    n = pts.shape[0]
    if len({tuple(r) for r in pts.tolist()}) != n:
        return False
    for i in range(n):
        diff = np.abs(pts[i + 1 :] - pts[i])
        cdiff = np.minimum(diff, 7 - diff)
        if not np.all(np.max(cdiff, axis=1) >= 2):
            return False
    return True


def verify_alpha_global_b0_b2() -> dict[str, Any]:
    rg = json.loads((C5 / "alpha_global_b0_b2/results.json").read_text(encoding="utf-8"))

    # 1. Exact 1D s_1(u) and g_1(u) from Lovasz theta(C_7)
    s1 = np.array(
        [(COS_PI7 + math.cos(2.0 * math.pi * 3.0 * u / 7.0)) / (1.0 + COS_PI7) for u in range(7)],
        dtype=np.float64,
    )
    s1[1] = 0.0
    s1[6] = 0.0
    g1 = 1.0 - (s1 - np.eye(7)[0]) / ALPHA1
    assert abs(s1[0] - 1.0) < 1e-15 and abs(s1.sum() - THETA_C7) < 1e-14

    # 2. Explicit 4D FFT check of closed-form shell spectrum of s_4(ϑ)
    d = 4
    N = 7**d
    g4 = g1
    for _ in range(d - 1):
        g4 = np.multiply.outer(g4, g1)
    s4 = (ALPHA1**d) * (1.0 - g4)
    s4[(0,) * d] = 1.0
    s4_hat = np.fft.fftn(s4)
    max_imag = float(np.max(np.abs(s4_hat.imag)))
    s4_hat_r = s4_hat.real

    # Closed-form shell spectrum
    b1d = np.array([1 if k in (3, 4) else 0 for k in range(7)], dtype=np.int64)
    b4 = b1d[:, None, None, None] + b1d[None, :, None, None] + b1d[None, None, :, None] + b1d[None, None, None, :]
    cf4 = np.where(b4 == 0, 0.0, 1.0 - (-GAMMA) ** b4)
    cf4[(0, 0, 0, 0)] = THETA_C7**d
    shell_fft_err = float(np.max(np.abs(s4_hat_r - cf4)))

    # 3. Noise stability domination S_eta(s_d) <= S_eta(Ber(ϑ/7)^{⊗d}) at d=4,6,8, eta in {0.5,0.7,0.9}
    mu1 = THETA_C7 / 7.0
    ns_checks = []
    ns_all_ok = True
    for dd in (4, 6, 8):
        mu_d = mu1**dd
        for eta in (0.5, 0.7, 0.9):
            # Exact closed form via 1D sum:
            # sum_xi eta^{wt(xi)} s_hat(xi) = theta^d + (1+6*eta)^d - (1+(theta-1)*eta)^d - ...
            # Check exact: (1/7^d) sum_xi eta^{wt(xi)} (1 - prod_j (alpha1 g1_hat(xi_j)))
            # Since alpha1 g1_hat = 1 on {0,1,2,5,6} (1+4eta) and -gamma on {3,4} (-2*gamma*eta)
            # sum_xi eta^{wt(xi)} (alpha1 g1_hat) = 1 + 4*eta - 2*gamma*eta = 1 + (4 - 2*gamma)*eta = 1 + (theta - 1)*eta
            # And delta_0 contributes theta^d - 1 + 1 = theta^d (minus 1 from 1-prod at 0 = 0!)
            # Wait: at xi=0, 1 - 1 = 0, so (1/7^d) sum_{xi} eta^{wt} s_hat = mu_d*(theta^d) / ...
            # Let's check directly from definition:
            # s_hat(xi) = theta^d [xi=0] + [xi!=0]*(1 - prod_j h(xi_j)), h(0..2,5..6)=1, h(3,4)=-gamma.
            # So sum_{xi} eta^{wt(xi)} s_hat(xi) = theta^d + ((1+6*eta)^d - 1) - ((1+(4-2*gamma)*eta)^d - 1)
            #                                    = theta^d + (1+6*eta)^d - (1+(theta-1)*eta)^d
            a = mu1
            b = (1.0 + 6.0 * eta) / 7.0
            c = (1.0 + (THETA_C7 - 1.0) * eta) / 7.0
            S_sd = mu_d * (a**dd + b**dd - c**dd)
            S_ber = (mu1**2 + eta * mu1 * (1.0 - mu1)) ** dd
            ok = S_sd <= S_ber
            if not ok:
                ns_all_ok = False
            # Cross-check against d=4 explicit FFT
            fft_err = None
            if dd == 4:
                wt1 = np.array([0] + [1] * 6, dtype=np.int64)
                wt4 = wt1[:, None, None, None] + wt1[None, :, None, None] + wt1[None, None, :, None] + wt1[None, None, None, :]
                S_fft = float((mu_d / (7**4)) * np.sum((eta**wt4) * s4_hat_r))
                fft_err = abs(S_fft - S_sd)
                if fft_err > 1e-13:
                    ns_all_ok = False
            ns_checks.append({
                "d": dd, "eta": eta,
                "S_sd": S_sd, "S_ber": S_ber,
                "ratio": S_sd / S_ber, "ok": ok,
                "fft_err_d4": fft_err,
            })

    # 4. Physical integrality floor M * s_d(u) >= 1 for d = 4..10
    min_phys_checks = []
    min_phys_ok = True
    max_abs_g1_ne = float(np.max(np.abs(g1[[2, 3, 4, 5]])))
    # Exact max positive product prod g1(u_j) with >=1 non-edge coord is max(g1(3), g1(2)^2) since g1(2) < 0 < g1(3)
    max_pos_g1_prod = float(max(g1[3], g1[2] ** 2))
    sd_by_d = {row["d"]: row for row in rg["sd_exact_d4_to_d10"]}
    for dd in range(4, 11):
        val = ((THETA_C7**2) / 7.0) ** dd * (1.0 - max_pos_g1_prod)
        val_cons = ((THETA_C7**2) / 7.0) ** dd * (1.0 - max_abs_g1_ne)
        ref = sd_by_d[dd]["min_pos_M_p_phys"]
        err = abs(val - ref)
        ok = (val >= 1.0) and (val_cons >= 1.0) and (err < 1e-12)
        if not ok:
            min_phys_ok = False
        min_phys_checks.append({
            "d": dd, "min_Mp_exact": val, "min_Mp_cons_abs_g12": val_cons,
            "ref": ref, "abs_err": err, "ge_1": val >= 1.0,
        })

    # 5. Direct Parseval & spectral checks on d4_M108.txt and d5_M367.txt
    rc_by_name = {row["name"]: row for row in rg["real_codes"]}
    code_checks = {}
    codes_ok = True
    for cname, spath, dd in [("d4_M108", SEED_D4, 4), ("d5_M367", SEED_D5, 5)]:
        pts = load_code_pts(spath)
        assert pts.shape[1] == dd
        is_ok = verify_c7_is_pts(pts)
        M = pts.shape[0]
        N_c = 7**dd
        x = np.zeros((7,) * dd, dtype=np.float64)
        x[tuple(pts.T)] = 1.0
        xhat = np.fft.fftn(x)
        phat = (np.abs(xhat) ** 2) / M

        # Exact direct additive energy via autocorrelation r_{I-I}(u) = IFFT(|xhat|^2) rounded to int
        # Wait: do true direct O(M^2) pair-difference count for zero-circularity!
        diff_counts: Counter[tuple[int, ...]] = Counter()
        pts_list = [tuple(int(v) for v in r) for r in pts]
        for u in pts_list:
            for v in pts_list:
                diff_counts[tuple((v[j] - u[j]) % 7 for j in range(dd))] += 1
        E_direct = sum(c * c for c in diff_counts.values())
        E_fourier = float((M**2 / N_c) * np.sum(phat**2))
        parseval_rel = abs(E_direct - E_fourier) / E_direct

        # Shell mask
        b_cnt = np.zeros((7,) * dd, dtype=np.int64)
        for ax in range(dd):
            idx = [None] * dd
            idx[ax] = slice(None)
            b_cnt += b1d[tuple(idx)]
        nz_mask = np.ones((7,) * dd, dtype=bool)
        nz_mask[(0,) * dd] = False
        phat_nz = phat[nz_mask]
        max_nz = float(np.max(phat_nz))
        max_nz_over_M = max_nz / M
        flat_argmax = int(np.argmax(np.where(nz_mask, phat, -1.0)))
        peak_coord = np.unravel_index(flat_argmax, (7,) * dd)
        peak_b = int(b_cnt[peak_coord])
        nz_L2_over_N = float(np.sum(phat_nz**2) / N_c)
        tv_nz = float(np.sum(np.abs(phat_nz - 1.0)) / N_c)

        ref = rc_by_name[cname]
        diffs = {
            "M": abs(M - ref["M"]),
            "E_plus_rel": abs(E_direct - ref["E_plus"]) / E_direct,
            "max_nz_phat_over_M": abs(max_nz_over_M - ref["max_nz_phat_over_M"]),
            "fourier_L2_nz_over_N": abs(nz_L2_over_N - ref["fourier_L2_nz_over_N"]),
            "tv_nz_from_unif": abs(tv_nz - ref["tv_nz_from_unif"]),
        }
        max_d = max(diffs.values())
        ok = is_ok and parseval_rel < 1e-13 and peak_b == 1 and max_d < 1e-12
        if not ok:
            codes_ok = False
        code_checks[cname] = {
            "ok": ok,
            "zero_conflict": is_ok,
            "M": M,
            "E_direct": E_direct,
            "E_fourier": E_fourier,
            "parseval_rel_err": parseval_rel,
            "max_nz_over_M": max_nz_over_M,
            "peak_coord": list(int(v) for v in peak_coord),
            "peak_b": peak_b,
            "nz_L2_over_N": nz_L2_over_N,
            "tv_nz": tv_nz,
            "diffs_vs_results_json": diffs,
        }

    passed = (max_imag < 1e-14) and (shell_fft_err < 1e-13) and ns_all_ok and min_phys_ok and codes_ok
    return {
        "status": "PASS" if passed else "FAIL",
        "sd_d4_fft_max_imag": max_imag,
        "sd_d4_shell_spectrum_max_err": shell_fft_err,
        "noise_stability_checks": ns_checks,
        "min_phys_d4_to_d10": min_phys_checks,
        "code_checks": code_checks,
    }


# =============================================================================
# 3B. Zero-Shared-Code Check: Alpha-D6-Exact-Close
# =============================================================================
def b3_canon_orb(diff: tuple[int, int, int]) -> tuple[int, int, int]:
    return tuple(sorted(min(x, 7 - x) for x in diff))  # type: ignore[return-value]


def exact_qrho_census(max_d: int = 8) -> dict[str, Any]:
    """Exact cubic field Q(rho), rho = 2 cos(pi/7), minpoly rho^3 - rho^2 - 2 rho + 1 = 0."""
    # Represent element a + b*rho + c*rho^2 with exact Python Fractions
    def mul(x: tuple[Fraction, Fraction, Fraction], y: tuple[Fraction, Fraction, Fraction]) -> tuple[Fraction, Fraction, Fraction]:
        # rho^3 = rho^2 + 2 rho - 1
        # rho^4 = rho^3 + 2 rho^2 - rho = 3 rho^2 + rho - 1
        c0 = x[0] * y[0]
        c1 = x[0] * y[1] + x[1] * y[0]
        c2 = x[0] * y[2] + x[1] * y[1] + x[2] * y[0]
        c3 = x[1] * y[2] + x[2] * y[1]
        c4 = x[2] * y[2]
        return (
            c0 - c3 - c4,
            c1 + 2 * c3 + c4,
            c2 + c3 + 3 * c4,
        )

    def pow_q(x: tuple[Fraction, Fraction, Fraction], e: int) -> tuple[Fraction, Fraction, Fraction]:
        res = (Fraction(1), Fraction(0), Fraction(0))
        for _ in range(e):
            res = mul(res, x)
        return res

    # w_1(k) = 2 + 2 cos(2 pi k / 7)
    # Using cos(2 pi / 7) = (rho^2 - 2)/2 -> w_1(1) = rho^2
    # cos(4 pi / 7) = -rho/2 -> w_1(2) = 2 - rho
    # cos(6 pi / 7) = -(rho^2 - rho - 1)/2 -> w_1(3) = 1 + rho - rho^2? Let's verify exact identities!
    # We know rho = 2 cos(pi/7).
    # w_1(1) = 4 cos^2(pi/7) = rho^2.
    # w_1(2) = 4 cos^2(2pi/7) = 2 + 2 cos(4pi/7). Since cos(4pi/7) = -cos(3pi/7) and 2cos(3pi/7) = rho^3 - 3rho = (rho^2+2rho-1)-3rho = rho^2-rho-1:
    #   Wait: 2cos(2pi/7) = rho^2 - 2; 2cos(3pi/7) = rho^3 - 3rho = rho^2 - rho - 1; 2cos(4pi/7) = -2cos(3pi/7) = 1 + rho - rho^2.
    #   So w_1(2) = 2 + 1 + rho - rho^2 = 3 + rho - rho^2!
    # Check sum: 2 + 2cos(2pi/7) + 2cos(4pi/7) + 2cos(6pi/7) = 6 + 2cos(2pi/7)+2cos(4pi/7)+2cos(6pi/7) = 6 + (-1) = 5.
    # 2cos(6pi/7) = -2cos(pi/7) = -rho => w_1(3) = 2 - rho!
    one = (Fraction(1), Fraction(0), Fraction(0))
    w1_1 = (Fraction(0), Fraction(0), Fraction(1))       # rho^2
    w1_2 = (Fraction(3), Fraction(1), Fraction(-1))      # 3 + rho - rho^2
    w1_3 = (Fraction(2), Fraction(-1), Fraction(0))      # 2 - rho

    # Numerically sanity-check all three exact representations
    r = 2.0 * math.cos(math.pi / 7.0)
    def ev(el: tuple[Fraction, Fraction, Fraction]) -> float:
        return float(el[0]) + float(el[1]) * r + float(el[2]) * (r**2)

    w1_num = [4.0 * math.cos(math.pi * k / 7.0) ** 2 for k in (1, 2, 3)]
    assert abs(ev(w1_1) - w1_num[0]) < 1e-14
    assert abs(ev(w1_2) - w1_num[1]) < 1e-14
    assert abs(ev(w1_3) - w1_num[2]) < 1e-14

    prod_123 = mul(mul(w1_1, w1_2), w1_3)
    w_3111 = mul(pow_q((Fraction(4), Fraction(0), Fraction(0)), 3), prod_123)
    sum_123 = tuple(w1_1[i] + w1_2[i] + w1_3[i] for i in range(3))
    assert sum_123 == (Fraction(5), Fraction(0), Fraction(0))

    # Exact algebraic sign test via high-precision interval check / Sturm-like rational isolation of rho
    # Minimal poly f(t) = t^3 - t^2 - 2t + 1, root rho in (1.8019377358, 1.8019377359)
    # Better: evaluate exact polynomial at rational interval endpoints using Fraction? Since d<=8, w is tiny;
    # for exact zero check: (a,b,c) == (0,0,0) iff zero in Q(rho) because {1, rho, rho^2} is a Q-basis!
    lo = Fraction(1801937735804838, 10**15)
    hi = Fraction(1801937735804839, 10**15)
    def minpoly(t: Fraction) -> Fraction:
        return t**3 - t**2 - 2 * t + 1
    assert minpoly(lo) < 0 < minpoly(hi)

    def sign_exact(el: tuple[Fraction, Fraction, Fraction]) -> int:
        if el == (Fraction(0), Fraction(0), Fraction(0)):
            return 0
        # Refine interval [a, b] until quadratic sign is unambiguous via monotonic/convex bound
        a, b = lo, hi
        for _ in range(40):
            # Bound el(t) = c0 + c1*t + c2*t^2 on [a, b]
            vals = [el[0] + el[1] * a + el[2] * a * a, el[0] + el[1] * b + el[2] * b * b]
            # Check vertex if inside [a, b]
            if el[2] != 0:
                v = -el[1] / (2 * el[2])
                if a <= v <= b:
                    vals.append(el[0] + el[1] * v + el[2] * v * v)
            if min(vals) > 0:
                return 1
            if max(vals) < 0:
                return -1
            mid = (a + b) / 2
            if minpoly(mid) < 0:
                a = mid
            else:
                b = mid
        raise RuntimeError(f"Could not certify sign of {el}")

    # Enumerate B_6 orbits strictly
    d = 6
    target = (Fraction(2**d), Fraction(0), Fraction(0))
    total_orbs = 0
    nz_orbs = 0
    gt_orbs = 0
    gt_modes = 0
    eq_orbs = 0
    eq_modes = 0
    b6_gt_list = []
    for o0 in range(d + 1):
        for o1 in range(d - o0 + 1):
            for o2 in range(d - o0 - o1 + 1):
                o3 = d - o0 - o1 - o2
                total_orbs += 1
                if o0 == d:
                    continue
                nz_orbs += 1
                modes = math.factorial(d) // (math.factorial(o0) * math.factorial(o1) * math.factorial(o2) * math.factorial(o3)) * (2 ** (o1 + o2 + o3))
                w_el = mul(
                    pow_q((Fraction(4), Fraction(0), Fraction(0)), o0),
                    mul(pow_q(w1_1, o1), mul(pow_q(w1_2, o2), pow_q(w1_3, o3))),
                )
                diff_el = (w_el[0] - target[0], w_el[1] - target[1], w_el[2] - target[2])
                s = sign_exact(diff_el)
                in_bge1 = o3 >= 1
                if in_bge1:
                    if s > 0:
                        gt_orbs += 1
                        gt_modes += modes
                        b6_gt_list.append({"orbit": [o0, o1, o2, o3], "modes": modes, "w": ev(w_el)})
                    elif s == 0:
                        eq_orbs += 1
                        eq_modes += modes
                        assert [o0, o1, o2, o3] == [3, 1, 1, 1]

    return {
        "w1_123_eq_1": prod_123 == one,
        "w_3111_eq_64": w_3111 == (Fraction(64), Fraction(0), Fraction(0)),
        "B6_total_orbs": total_orbs,
        "B6_nz_orbs": nz_orbs,
        "B6_Bge1_w_gt_64_orbs": gt_orbs,
        "B6_Bge1_w_gt_64_modes": gt_modes,
        "B6_Bge1_w_eq_64_orbs": eq_orbs,
        "B6_Bge1_w_eq_64_modes": eq_modes,
        "B6_w_gt_64_orbits": b6_gt_list,
    }


def verify_alpha_d6_exact() -> dict[str, Any]:
    ra = json.loads((C5 / "alpha_d6_exact/results.json").read_text(encoding="utf-8"))
    c4r = json.loads((C4_DIR / "results.json").read_text(encoding="utf-8"))
    a_frozen = np.array(
        c4r["recorded_exact_results_summary"]["d6_conical_candidate_OPEN_NOT_PROVED"]["a_n"],
        dtype=np.float64,
    )

    I_star = [121, 226, 110, 135, 186, 280, 34, 308, 107, 1, 63, 245, 29, 88, 212, 16, 126, 124, 257, 221, 240, 98, 161, 19, 292, 4, 6]
    assert len(I_star) == 27 and len(set(I_star)) == 27
    pts = [(v // 49, (v // 7) % 7, v % 7) for v in I_star]

    # Exact canonical 17 B_3 non-edge orbits (including (0,0,0))
    orbs_17 = sorted(
        {
            (d1, d2, d3)
            for d1 in range(4)
            for d2 in range(d1, 4)
            for d3 in range(d2, 4)
            if (d1, d2, d3) == (0, 0, 0) or d3 >= 2
        }
    )
    assert len(orbs_17) == 17
    orb_idx = {o: i for i, o in enumerate(orbs_17)}

    counts = np.zeros(17, dtype=np.int64)
    conflicts = 0
    for u in pts:
        for v in pts:
            d = ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7, (v[2] - u[2]) % 7)
            o = b3_canon_orb(d)
            if o not in orb_idx:
                conflicts += 1
            else:
                counts[orb_idx[o]] += 1

    expected_counts = [27, 26, 26, 92, 8, 14, 76, 26, 78, 24, 26, 140, 22, 26, 36, 70, 12]
    counts_match = counts.tolist() == expected_counts
    val_I_star = float(counts @ a_frozen)
    lp_min_af = float(ra["goal_a"]["a_frozen_d6_th_LP_pure"]["lp_min"])
    af_ref_val = float(ra["goal_a"]["refutation_witness_I_star"]["a_frozen_val"])

    # pool_v3 verification
    with np.load(C5 / "alpha_d6_exact/c7_3_pool_v3.npz", allow_pickle=False) as zp:
        pool_v3 = zp["samp"]
    n_rows, n_cols = pool_v3.shape
    all_finite = bool(np.all(np.isfinite(pool_v3)))
    all_nonneg = bool(np.all(pool_v3 >= 0))
    row_sums = pool_v3.sum(axis=1)
    n0 = pool_v3[:, 0]
    orbit_sums_ok = bool(np.all(row_sums == n0 * n0))
    unique_rows = len({tuple(r) for r in pool_v3.tolist()})
    I_star_in_pool = tuple(expected_counts) in {tuple(r) for r in pool_v3.tolist()}

    # cand_d6 a_n verification on pool_v3
    with np.load(C4_DIR / "cand_d6.npz", allow_pickle=False) as zc:
        a_cand = np.asarray(zc["a_n"], dtype=np.float64)
    cand_pool_max = float(np.max(pool_v3 @ a_cand))
    cand_lp_min = float(ra["goal_a"]["cand_d6_a_n_audit"]["d6_th_LP_pure"]["lp_min"])
    cand_ref_max = float(ra["goal_a"]["cand_d6_a_n_audit"]["pool_v3_max"])

    # a_new pool check
    a_new = np.asarray(ra["goal_a"]["new_stabilized_candidate_a_new"]["a_new_pure"], dtype=np.float64)
    a_new_pool_max = float(np.max(pool_v3 @ a_new))

    # Exact Q(rho) B_6 census
    qrho = exact_qrho_census(6)
    census_ok = (
        qrho["w1_123_eq_1"]
        and qrho["w_3111_eq_64"]
        and qrho["B6_total_orbs"] == 84
        and qrho["B6_nz_orbs"] == 83
        and qrho["B6_Bge1_w_gt_64_orbs"] == 7
        and qrho["B6_Bge1_w_gt_64_modes"] == 3036
        and qrho["B6_Bge1_w_eq_64_orbs"] == 1
        and qrho["B6_Bge1_w_eq_64_modes"] == 960
    )

    passed = (
        conflicts == 0
        and counts_match
        and int(counts.sum()) == 729
        and val_I_star > lp_min_af
        and abs(val_I_star - af_ref_val) < 1e-12
        and n_rows == 31061
        and n_cols == 17
        and all_finite
        and all_nonneg
        and orbit_sums_ok
        and unique_rows == 31061
        and I_star_in_pool
        and cand_pool_max > cand_lp_min
        and abs(cand_pool_max - cand_ref_max) < 1e-12
        and a_new_pool_max <= 1e-9
        and census_ok
    )
    return {
        "status": "PASS" if passed else "FAIL",
        "I_star": {
            "size": 27,
            "conflicts": conflicts,
            "counts": counts.tolist(),
            "counts_match_expected": counts_match,
            "orbit_sum": int(counts.sum()),
            "a_frozen_dot_n": val_I_star,
            "a_frozen_ref_val": af_ref_val,
            "lp_min_d6_vartheta": lp_min_af,
            "margin": val_I_star - lp_min_af,
            "in_pool_v3": I_star_in_pool,
        },
        "pool_v3": {
            "shape": [n_rows, n_cols],
            "all_finite": all_finite,
            "all_nonneg": all_nonneg,
            "orbit_sums_eq_n0_sq": orbit_sums_ok,
            "unique_rows": unique_rows,
        },
        "cand_d6": {
            "pool_v3_max": cand_pool_max,
            "ref_pool_v3_max": cand_ref_max,
            "lp_min": cand_lp_min,
            "broken_by": cand_pool_max - cand_lp_min,
        },
        "a_new_pool_v3_max": a_new_pool_max,
        "qrho_B6_census": qrho,
    }


# =============================================================================
# 3C. Zero-Shared-Code Check: Beta-NonEntrywise-Operators
# =============================================================================
def build_c7_adj() -> np.ndarray:
    A = np.zeros((7, 7), dtype=np.int64)
    for i in range(7):
        A[i, (i + 1) % 7] = 1
        A[i, (i - 1) % 7] = 1
    return A


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(na, dtype=np.int64), B + np.eye(nb, dtype=np.int64))
    P = P - np.eye(na * nb, dtype=np.int64)
    return (P > 0).astype(np.int64)


def lee7(x: int) -> int:
    x %= 7
    return min(x, 7 - x)


def verify_beta_nonentrywise() -> dict[str, Any]:
    rb = json.loads((C5 / "beta_nonentrywise/results.json").read_text(encoding="utf-8"))
    A7 = build_c7_adj()
    A49 = strong_prod(A7, A7)

    # Exact Lovasz X_lov(C_7) and B_2-symmetric X_*^{(2)}
    c2 = S_C7 - 1.0
    c3 = 2.0 * S_C7 - S_C7 * S_C7
    row7 = [1.0, 0.0, c2, c3, c3, c2, 0.0]
    X7 = np.array([[row7[(j - i) % 7] for j in range(7)] for i in range(7)], dtype=np.float64) / 7.0
    vals_b2 = {
        (0, 0): 1.0,
        (0, 1): 0.0,
        (1, 1): 0.0,
        (0, 2): c2 * c3,
        (0, 3): 0.0,
        (1, 2): (3.0 * S_C7 * S_C7 - 6.0 * S_C7 + 2.0) / 2.0,
        (1, 3): ((S_C7 - 1.0) ** 2) / 2.0,
        (2, 2): 0.0,
        (2, 3): c3 / 2.0,
        (3, 3): c2 * c3,
    }
    Xstar = np.zeros((49, 49), dtype=np.float64)
    for i in range(49):
        i1, i2 = i // 7, i % 7
        for j in range(49):
            j1, j2 = j // 7, j % 7
            d1, d2 = lee7(i1 - j1), lee7(i2 - j2)
            Xstar[i, j] = vals_b2[(min(d1, d2), max(d1, d2))]
    Xstar /= 49.0

    # 1. Motzkin-Straus W_* = 10(I + A_{C_7^2}) - J
    W_star = 10.0 * (np.eye(49) + A49) - np.ones((49, 49))
    ip_W_star = float(np.sum(W_star * Xstar))
    expected_ip = 10.0 - THETA_C7**2

    # Verify S10_witness and M=9.99 negative ray
    S10 = rb["phase1"]["S10_witness"]
    assert len(S10) == 10 and len(set(S10)) == 10
    s10_edges = int(np.triu(A49[np.ix_(S10, S10)], k=1).sum())
    assert s10_edges == 0
    deg1_verts = [v for v in range(49) if v not in S10 and int(np.sum(A49[v, S10])) == 1]
    assert len(deg1_verts) > 0
    v_out = deg1_verts[0]
    eps = 1e-4
    x_ray = np.zeros(49)
    x_ray[S10] = (1.0 - eps) / 10.0
    x_ray[v_out] = eps
    W_999 = 10.0 * np.eye(49) + 9.99 * A49 - np.ones((49, 49))
    ray_999_val = float(x_ray @ W_999 @ x_ray)

    # 2. Independent D_4-block-reduced Parrilo K_{49}^{(1)} SDP + strict Cholesky SOS cert
    # Vertex indexing: v = x*7 + y in Z_7^2. D_4 acts by permutations and sign flips.
    def d4_ops(v: int) -> list[int]:
        x, y = v // 7, v % 7
        pts = [
            (x, y), (-x, y), (x, -y), (-x, -y),
            (y, x), (-y, x), (y, -x), (-y, -x),
        ]
        return [((a % 7) * 7 + (b % 7)) for a, b in pts]

    # Build the 8 permutation matrices of D_4 on R^49
    perms = []
    for k in range(8):
        p = [d4_ops(v)[k] for v in range(49)]
        perms.append(p)
    # Build group algebra character/Reynolds projectors for D_4 irreps (A1, A2, B1, B2, E)
    # D_4 order 8 irreps:
    # A1: (e=1, r=1, r2=1, s=1, t=1), A2: (1, 1, 1, -1, -1), B1: (1, -1, 1, 1, -1), B2: (1, -1, 1, -1, 1), E: (2, 0, -2, 0, 0)
    # Identify each of our 8 ops by its action on (1,2):
    # 0:(x,y)=e, 1:(-x,y)=s_y, 2:(x,-y)=s_x, 3:(-x,-y)=r2, 4:(y,x)=t1, 5:(-y,x)=r+, 6:(y,-x)=r-, 7:(-y,-x)=t2
    chi_table = [
        ("A1", 1, [1, 1, 1, 1, 1, 1, 1, 1]),
        ("A2", 1, [1, -1, -1, 1, -1, 1, 1, -1]),
        ("B1", 1, [1, 1, 1, 1, -1, -1, -1, -1]),
        ("B2", 1, [1, -1, -1, 1, 1, -1, -1, 1]),
        ("E",  2, [2, 0, 0, -2, 0, 0, 0, 0]),
    ]
    perm_mats = []
    for p in perms:
        M = np.zeros((49, 49))
        for i, pi in enumerate(p):
            M[pi, i] = 1.0
        perm_mats.append(M)

    # Orthonormal basis U_tot = [U_A1, U_A2, U_B1, U_B2, U_E_sub] for D_4-invariant P
    # For 2D irrep E, restrict to one copy using projector (I + s_y)/2? Better: use real unitary basis from eigh of Reynolds + split!
    # Wait: E splits into two isomorphic copies under s_y = +1 and s_y = -1; any D_4-invariant P satisfies U_E^T P U_E = blkdiag(P_E, P_E)!
    block_bases: list[np.ndarray] = []
    block_mults: list[int] = []
    for name, dim, chi in chi_table:
        Proj = sum(chi[k] * perm_mats[k] for k in range(8)) * (dim / 8.0)
        vals, vecs = np.linalg.eigh(0.5 * (Proj + Proj.T))
        U = vecs[:, vals > 0.5]
        if dim == 1:
            block_bases.append(U)
            block_mults.append(1)
        else:
            # Split U into +1 and -1 eigenspaces of perm_mats[1] (s_y), which are swapped by perm_mats[4] (t1)? Actually s_y swaps nothing? Wait: s_y(x,y)=(-x,y), t1(x,y)=(y,x)
            # s_y acts as diag(1, -1) on E since chi_E(s_y)=0 and s_y^2=I!
            S_sub = U.T @ perm_mats[1] @ U
            sv, svec = np.linalg.eigh(0.5 * (S_sub + S_sub.T))
            U_plus = U @ svec[:, sv > 0.5]
            block_bases.append(U_plus)
            block_mults.append(2)

    d4_sizes = [U.shape[1] for U in block_bases]
    assert sum(m * s for m, s in zip(block_mults, d4_sizes)) == 49
    # Reconstruct full P = sum_b U_b P_b U_b^T (plus reflected copy for E using perm_mats[4] = t1, since t1 s_y t1 = s_x = r2 s_y = -s_y on E!)
    U_E_minus = perm_mats[4] @ block_bases[4]
    assert float(np.linalg.norm(block_bases[4].T @ U_E_minus)) < 1e-12

    # Build pair & triple orbits of Z_7^2 under Z_7^2 translation + D_4
    def v_sub(u: int, v: int) -> int:
        return (((u // 7 - v // 7) % 7) * 7 + ((u % 7 - v % 7) % 7))

    def orb_pair(a: int) -> tuple[int, ...]:
        return tuple(sorted(d4_ops(a)))[0:1]

    def orb_triple(a: int, b: int) -> tuple[int, int]:
        # Canonicalize unordered {0, a, b} under translations and D_4
        best = None
        for r in (0, a, b):
            s1, s2 = [v_sub(x, r) for x in (0, a, b) if x != r]
            for k in range(8):
                t1, t2 = d4_ops(s1)[k], d4_ops(s2)[k]
                cand = (min(t1, t2), max(t1, t2))
                if best is None or cand < best:
                    best = cand
        assert best is not None
        return best

    pair_reps = sorted({orb_pair(a)[0] for a in range(1, 49)})
    triple_reps_dict: dict[tuple[int, int], tuple[int, int]] = {}
    for a in range(1, 49):
        for b in range(a + 1, 49):
            key = orb_triple(a, b)
            if key not in triple_reps_dict:
                triple_reps_dict[key] = (a, b)
    triple_reps = list(triple_reps_dict.values())

    # Helper to extract coefficient of P[i, j] in terms of block variables P_b
    def P_expr_matrix(block_vars: list[Any]) -> np.ndarray:
        # Express P[i, j] directly as linear map from flattened block vars
        P_m = (
            block_bases[0] @ block_vars[0] @ block_bases[0].T
            + block_bases[1] @ block_vars[1] @ block_bases[1].T
            + block_bases[2] @ block_vars[2] @ block_bases[2].T
            + block_bases[3] @ block_vars[3] @ block_bases[3].T
            + block_bases[4] @ block_vars[4] @ block_bases[4].T
            + U_E_minus @ block_vars[4] @ U_E_minus.T
        )
        return P_m

    def solve_k1_d4(lam_fixed: float | None = None, y_fixed: float | None = None) -> dict[str, Any]:
        bvars = [cp.Variable((s, s), PSD=True) for s in d4_sizes]
        P_m = P_expr_matrix(bvars)
        if lam_fixed is None:
            lam_v = cp.Variable()
            y_v = cp.Variable()
            t_v = None
        else:
            lam_v = lam_fixed
            y_v = y_fixed
            t_v = cp.Variable()

        def We(a: int) -> Any:
            return (lam_v - 1.0) if a == 0 else ((y_v - 1.0) if A49[0, a] == 1 else -1.0)

        slacks = [We(0) - P_m[0, 0]]
        for a in pair_reps:
            na = v_sub(0, a)
            slacks.append(We(0) + 2.0 * We(a) - P_m[na, na] - 2.0 * P_m[0, a])
        for a, b in triple_reps:
            na, nb = v_sub(0, a), v_sub(0, b)
            ba, ab = v_sub(b, a), v_sub(a, b)
            c_trip = 2.0 * (We(a) + We(b) + We(ba))
            p_trip = 2.0 * (P_m[a, b] + P_m[na, ba] + P_m[nb, ab])
            slacks.append(c_trip - p_trip)

        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="Solution may be inaccurate.*", category=UserWarning)
            if lam_fixed is None:
                prob = cp.Problem(cp.Minimize(lam_v), [s >= 0 for s in slacks])
                prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=400)
                return {
                    "status": str(prob.status),
                    "lam": float(lam_v.value),
                    "y": float(y_v.value),
                    "block_vals": [np.asarray(bv.value, dtype=np.float64) for bv in bvars],
                }
            else:
                prob = cp.Problem(cp.Maximize(t_v), [s >= t_v for s in slacks])
                prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=400)
                return {
                    "status": str(prob.status),
                    "min_slack": float(t_v.value),
                    "block_vals": [np.asarray(bv.value, dtype=np.float64) for bv in bvars],
                }

    # Solve K^(1) optimum and certify strict SOS at lam=10.27, y=11.183
    vt1_res = solve_k1_d4()
    lam_cert, y_cert = 10.27, 11.183
    cert_res = solve_k1_d4(lam_cert, y_cert)
    eps_pd = 1e-6
    cholesky_ok = True
    blk_min_eigs = []
    P_cert = np.zeros((49, 49), dtype=np.float64)
    for b_idx, bv in enumerate(cert_res["block_vals"]):
        bsym = 0.5 * (bv + bv.T) + eps_pd * np.eye(bv.shape[0])
        me = float(np.linalg.eigvalsh(bsym).min())
        blk_min_eigs.append(me)
        try:
            np.linalg.cholesky(bsym)
        except np.linalg.LinAlgError:
            cholesky_ok = False
        U = block_bases[b_idx]
        P_cert += U @ bsym @ U.T
        if b_idx == 4:
            P_cert += U_E_minus @ bsym @ U_E_minus.T

    # Check ALL 1 + 48 + 1128 = 1177 polynomial coefficients of (sum x)^2 * x^T W x - sum_i x_i * x^T P^{(i)} x!
    def We_cert(a: int) -> float:
        return (lam_cert - 1.0) if a == 0 else ((y_cert - 1.0) if A49[0, a] == 1 else -1.0)

    c_diag = We_cert(0) - P_cert[0, 0]
    c_pairs = [We_cert(0) + 2.0 * We_cert(a) - P_cert[v_sub(0, a), v_sub(0, a)] - 2.0 * P_cert[0, a] for a in range(1, 49)]
    c_triples = []
    for a in range(1, 49):
        for b in range(a + 1, 49):
            na, nb = v_sub(0, a), v_sub(0, b)
            ba, ab = v_sub(b, a), v_sub(a, b)
            ct = 2.0 * (We_cert(a) + We_cert(b) + We_cert(ba)) - 2.0 * (
                P_cert[a, b] + P_cert[na, ba] + P_cert[nb, ab]
            )
            c_triples.append(ct)
    all_1177_min = min([c_diag] + c_pairs + c_triples)
    W_K1 = lam_cert * np.eye(49) + y_cert * A49 - np.ones((49, 49))
    ip_W_K1 = float(np.sum(W_K1 * Xstar))

    # 3. DNN-SE_2(n) = DNN_n identity check on X_lov(C_7) and X_*^{(2)}
    se2_checks = {}
    se2_ok = True
    for name, X in [("X_lov_C7", X7), ("X_star_2", Xstar)]:
        n = X.shape[0]
        tr = float(np.trace(X))
        # rho_{ij, kl} = X_{ik} X_{jl} / tr(X) = (X ⊗ X) / tr(X)
        rho = np.kron(X, X) / tr
        # Partial trace over B: tr_B(rho)[i, k] = sum_j rho[i*n+j, k*n+j]
        trB = np.trace(rho.reshape(n, n, n, n), axis1=1, axis2=3)
        trB_err = float(np.max(np.abs(trB - X)))
        min_ent = float(rho.min())
        min_eig_rho = float(np.linalg.eigvalsh(0.5 * (rho + rho.T)).min())
        # Partial transpose rho^{T_B}[i*n+j, k*n+l] = rho[i*n+l, k*n+j]
        rho_TB = rho.reshape(n, n, n, n).transpose(0, 3, 2, 1).reshape(n * n, n * n)
        min_eig_TB = float(np.linalg.eigvalsh(0.5 * (rho_TB + rho_TB.T)).min())
        # Wait: verify algebraically rho^{T_B} = X ⊗ X^T / tr(X)
        tb_alg_err = float(np.max(np.abs(rho_TB - np.kron(X, X.T) / tr)))
        ok = (trB_err < 1e-14) and (min_ent >= -1e-15) and (min_eig_rho >= -1e-13) and (min_eig_TB >= -1e-13) and (tb_alg_err < 1e-14)
        if not ok:
            se2_ok = False
        se2_checks[name] = {
            "ok": ok, "trB_err": trB_err, "min_entry": min_ent,
            "min_eig_rho": min_eig_rho, "min_eig_TB": min_eig_TB, "tb_alg_err": tb_alg_err,
        }

    # 4. M_n^{(0.5)} check on X_*^{(2)}
    w, V = np.linalg.eigh(0.5 * (Xstar + Xstar.T))
    Xstar_sqrt = (V * np.sqrt(np.maximum(w, 0.0))) @ V.T
    min_sqrt_entry = float(Xstar_sqrt.min())
    ref_sqrt_entry = float(rb["phase2"]["candidate4_matrix_monotone_entropy"]["matrix_power_min_entries"]["X_star_2"]["min_entry_X_pow_r"]["0.500"])

    passed = (
        abs(ip_W_star - expected_ip) < 1e-12
        and abs(ip_W_star - rb["phase1"]["W_star_motzkin_straus"]["inner_prod_X_star_2"]) < 1e-12
        and ray_999_val < 0.0
        and abs(vt1_res["lam"] - rb["phase1"]["vartheta_1_C7_sq"]["clarabel"]) < 1e-4
        and cholesky_ok
        and all_1177_min > 0.0
        and abs(ip_W_K1 - (10.27 - THETA_C7**2)) < 1e-12
        and se2_ok
        and min_sqrt_entry < 0.0
        and abs(min_sqrt_entry - ref_sqrt_entry) < 1e-12
    )
    return {
        "status": "PASS" if passed else "FAIL",
        "W_star": {
            "inner_prod_X_star_2": ip_W_star,
            "expected_10_minus_theta2": expected_ip,
            "S10_edges": s10_edges,
            "deg1_outside_verts": len(deg1_verts),
            "M_999_ray_val": ray_999_val,
        },
        "W_K1_independent_d4_sos": {
            "d4_block_sizes": d4_sizes,
            "pair_reps": len(pair_reps),
            "triple_reps": len(triple_reps),
            "vt1_status": vt1_res["status"],
            "vt1_lam": vt1_res["lam"],
            "vt1_ref_clarabel": rb["phase1"]["vartheta_1_C7_sq"]["clarabel"],
            "cholesky_all_5_blocks_pd": cholesky_ok,
            "block_min_eigs": blk_min_eigs,
            "all_1177_coeffs_count": 1 + len(c_pairs) + len(c_triples),
            "all_1177_coeffs_min": all_1177_min,
            "inner_prod_X_star_2": ip_W_K1,
        },
        "DNN_SE2_collapse": se2_checks,
        "M_05_X_star_2": {
            "min_entry": min_sqrt_entry,
            "ref_entry": ref_sqrt_entry,
            "abs_err": abs(min_sqrt_entry - ref_sqrt_entry),
        },
    }


# =============================================================================
# 3D. Zero-Shared-Code Check: Beta-F1c-K4-Pinch
# =============================================================================
def build_c5() -> np.ndarray:
    A = np.zeros((5, 5), dtype=np.int64)
    for i in range(5):
        A[i, (i + 1) % 5] = 1
        A[i, (i - 1) % 5] = 1
    return A


def build_h8() -> np.ndarray:
    # Paley-17 induced on S8 = [0, 1, 3, 4, 5, 8, 13, 16]
    qr = {(x * x) % 17 for x in range(1, 17)}
    P17 = np.zeros((17, 17), dtype=np.int64)
    for i in range(17):
        for j in range(17):
            if i != j and ((i - j) % 17) in qr:
                P17[i, j] = 1
    S8 = [0, 1, 3, 4, 5, 8, 13, 16]
    P8 = P17[np.ix_(S8, S8)]
    return 1 - np.eye(8, dtype=np.int64) - P8


def verify_cohom(A_src: np.ndarray, A_dst: np.ndarray, f: list[int]) -> bool:
    n = A_src.shape[0]
    for i in range(n):
        for j in range(i + 1, n):
            if A_src[i, j] == 0 and (f[i] == f[j] or A_dst[f[i], f[j]] != 0):
                return False
    return True


def th_support_clarabel(A_factor_for_D: np.ndarray, c: list[float], cap_sum: float | None) -> tuple[float, str]:
    """Compute max_{y in D(G)} c^T y where D(G) = TH(Gbar) cap {y>=0, sum y <= cap_sum}."""
    A_bar = 1 - np.eye(A_factor_for_D.shape[0], dtype=np.int64) - A_factor_for_D
    n = A_bar.shape[0]
    x = cp.Variable(n)
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
        [cp.reshape(x, (n, 1), order="C"), Y],
    ])
    cons: list[Any] = [M >> 0, cp.diag(Y) == x, x >= 0.0]
    edges = np.argwhere(np.triu(A_bar, k=1) == 1)
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    if cap_sum is not None:
        cons.append(cp.sum(x) <= cap_sum)
    prob = cp.Problem(cp.Maximize(np.asarray(c, dtype=np.float64) @ x), cons)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Solution may be inaccurate.*", category=UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=400)
    return float(prob.value), str(prob.status)


def verify_beta_f1c_k4() -> dict[str, Any]:
    rf = json.loads((C5 / "beta_f1c_k4/results.json").read_text(encoding="utf-8"))
    A5 = build_c5()
    A7 = build_c7_adj()
    A7c = 1 - np.eye(7, dtype=np.int64) - A7
    H8 = build_h8()
    H8c = 1 - np.eye(8, dtype=np.int64) - H8

    # Verify cohomomorphism H_8 <= C_7
    cohom_ok = verify_cohom(H8, A7, [0, 4, 6, 3, 1, 5, 5, 2])

    prod_defs = {
        "C_7^3_x_Cbar_7": (strong_prod(strong_prod(strong_prod(A7, A7), A7), A7c), A7c, 7, True),
        "C_7^3_x_Hbar_8": (strong_prod(strong_prod(strong_prod(A7, A7), A7), H8c), H8c, 8, True),
        "C_7^3_x_C_5": (strong_prod(strong_prod(strong_prod(A7, A7), A7), A5), A5, 5, False),
        "C_7^2_x_C_5^2": (strong_prod(strong_prod(strong_prod(A7, A7), A5), A5), strong_prod(A5, A5), 25, False),
    }

    witness_checks: dict[str, Any] = {}
    all_w_ok = True
    for pname, (A_p, _, mod_w, _) in prod_defs.items():
        plist = []
        for w in rf["products"][pname]["witnesses"]:
            verts = w["verts"]
            no_dup = len(verts) == len(set(verts))
            edges = int(np.triu(A_p[np.ix_(verts, verts)], k=1).sum()) if no_dup else -1
            m_obs = [0] * mod_w
            for v in verts:
                m_obs[v % mod_w] += 1
            m_match = (m_obs == w["m"]) if "m" in w else True
            size_match = len(verts) == w["size"]
            ok = no_dup and edges == 0 and m_match and size_match
            if not ok:
                all_w_ok = False
            plist.append({
                "label": w["label"],
                "size": len(verts),
                "edges": edges,
                "m_match": m_match,
                "ok": ok,
            })
        witness_checks[pname] = plist

    # Also check C_7^2 ⊠ Cbar_7^2 witness_I49
    A_72_7c2 = strong_prod(strong_prod(strong_prod(A7, A7), A7c), A7c)
    w49 = rf["products"]["C_7^2_x_Cbar_7^2"]["witness_I49"]
    e49 = int(np.triu(A_72_7c2[np.ix_(w49, w49)], k=1).sum())
    w49_ok = len(w49) == 49 and len(set(w49)) == 49 and e49 == 0
    if not w49_ok:
        all_w_ok = False
    witness_checks["C_7^2_x_Cbar_7^2"] = [{"label": "I_49", "size": len(w49), "edges": e49, "ok": w49_ok}]

    # Independent CLARABEL h_D(m) and crossing max_r0 checks on the 4 top witnesses
    top_specs = [
        ("C_7^3_x_Cbar_7", "m=[9,8,9,8,9,14,14]", A7c, [9, 8, 9, 8, 9, 14, 14], True),
        ("C_7^3_x_Cbar_7", "m=[3,2,2,2,3,28,28]", A7c, [3, 2, 2, 2, 3, 28, 28], True),
        ("C_7^3_x_C_5", "m=[3,3,30,3,30]", A5, [3, 3, 30, 3, 30], False),
        ("C_7^3_x_Hbar_8", "m=[15,15,15,15,3,2,2,3]", H8c, [15, 15, 15, 15, 3, 2, 2, 3], True),
    ]
    clarabel_checks = []
    all_cl_ok = True
    for pname, substr, A_fac, m_vec, capped in top_specs:
        # Find matching witness in results.json
        matches = [w for w in rf["products"][pname]["witnesses"] if w["m"] == m_vec]
        assert len(matches) == 1, (pname, m_vec)
        ref = matches[0]
        cap = (1.0 / R0_LB) if capped else None
        h_val, st = th_support_clarabel(A_fac, m_vec, cap)
        lhs = (R0_LB**3) * h_val
        def g_cross(r0: float) -> float:
            hv, _ = th_support_clarabel(A_fac, m_vec, (1.0 / r0) if capped else None)
            return (r0**3) * hv - 1.0
        max_r0 = brentq(g_cross, 0.3015, 0.3200, xtol=1e-7)
        h_err = abs(h_val - ref["h_at_0306858"])
        lhs_err = abs(lhs - ref["lhs_at_0306858"])
        r0_err = abs(max_r0 - ref["max_r0"])
        ok = (lhs < 1.0) and (h_err < 1e-4) and (lhs_err < 1e-5) and (r0_err < 1e-5)
        if not ok:
            all_cl_ok = False
        clarabel_checks.append({
            "product": pname, "m": m_vec, "status": st,
            "h_0306858": h_val, "ref_h": ref["h_at_0306858"], "h_err": h_err,
            "lhs_0306858": lhs, "ref_lhs": ref["lhs_at_0306858"], "lhs_err": lhs_err,
            "max_r0": max_r0, "ref_max_r0": ref["max_r0"], "r0_err": r0_err,
            "ok": ok,
        })

    # Counterfactual kill threshold checks
    cf_ref = rf["products"]["C_7^3_x_Cbar_7"]["counterfactual_kill_thresholds"]
    cf_checks = []
    all_cf_ok = True
    for key, m_vec, exp_flat in [
        ("skew_a7_73", [7, 7, 7, 7, 7, 19, 19], math.sqrt(7.0 / 73.0)),
        ("skew_a9_75", [9, 9, 9, 9, 9, 15, 15], math.sqrt(7.0 / 75.0)),
        ("flat_77", [11, 11, 11, 11, 11, 11, 11], 1.0 / math.sqrt(11.0)),
    ]:
        h_val, _ = th_support_clarabel(A7c, m_vec, 1.0 / R0_LB)
        lhs = (R0_LB**3) * h_val
        def gc(r0: float) -> float:
            hv, _ = th_support_clarabel(A7c, m_vec, 1.0 / r0)
            return (r0**3) * hv - 1.0
        cross = brentq(gc, 0.30142, 0.312, xtol=1e-7)
        ref = cf_ref[key]
        ok = (
            lhs > 1.0
            and abs(h_val - ref["h_at_0306858"]) < 1e-4
            and abs(lhs - ref["r0_3_h_at_0306858"]) < 1e-5
            and abs(cross - ref["exact_crossing_r0"]) < 1e-5
            and abs(exp_flat - ref["flat_bound_sqrt_7_over_s"]) < 1e-6
        )
        if not ok:
            all_cf_ok = False
        cf_checks.append({
            "key": key, "m": m_vec, "sum": sum(m_vec),
            "h_0306858": h_val, "lhs_0306858": lhs,
            "crossing_r0": cross, "ref_crossing_r0": ref["exact_crossing_r0"],
            "flat_bound": exp_flat, "ok": ok,
        })

    passed = cohom_ok and all_w_ok and all_cl_ok and all_cf_ok
    return {
        "status": "PASS" if passed else "FAIL",
        "H8_le_C7_cohom_verified": cohom_ok,
        "total_witnesses_checked": sum(len(v) for v in witness_checks.values()),
        "witness_checks": witness_checks,
        "clarabel_top_witness_checks": clarabel_checks,
        "counterfactual_kill_checks": cf_checks,
    }


def main() -> int:
    t0 = time.perf_counter()
    print("[1/5] Snapshotting pre-run SHA-256 hashes of all chunk5 team files...", flush=True)
    hashes_before = snapshot_team_hashes()

    print("[2/5] Running inventory, AST, compile -W error, JSON/NPZ & hygiene checks...", flush=True)
    hygiene = check_inventory_and_hygiene()
    print(f"  -> {hygiene['status']} ({hygiene['counts']})", flush=True)

    print("[3/5] Running isolated fresh reruns of 3 fast scripts...", flush=True)
    reruns = run_isolated_reruns()
    for k, v in reruns["runs"].items():
        cmp_s = v.get("comparison", {})
        print(f"  -> {k}: {v['status']} rc={v['rc']} dt={v['elapsed_s']}s stderr={v['stderr_len']} max_diff={cmp_s.get('max_abs_diff')} mis={cmp_s.get('n_mismatches_over_tol')}", flush=True)

    print("[4/5] Running zero-shared-code math spot-checks on ALL 4 teams...", flush=True)
    c_ag = verify_alpha_global_b0_b2()
    print(f"  -> alpha_global_b0_b2: {c_ag['status']} (fft_err={c_ag['sd_d4_shell_spectrum_max_err']:.2e})", flush=True)
    c_ad = verify_alpha_d6_exact()
    print(f"  -> alpha_d6_exact: {c_ad['status']} (I* val={c_ad['I_star']['a_frozen_dot_n']:+.6f} margin={c_ad['I_star']['margin']:+.6f}, B6 gt={c_ad['qrho_B6_census']['B6_Bge1_w_gt_64_orbs']}/{c_ad['qrho_B6_census']['B6_Bge1_w_gt_64_modes']})", flush=True)
    c_bn = verify_beta_nonentrywise()
    print(f"  -> beta_nonentrywise: {c_bn['status']} (W*={c_bn['W_star']['inner_prod_X_star_2']:.6f}, vt1={c_bn['W_K1_independent_d4_sos']['vt1_lam']:.6f}, min_1177={c_bn['W_K1_independent_d4_sos']['all_1177_coeffs_min']:.2e}, sqrt_min={c_bn['M_05_X_star_2']['min_entry']:.5f})", flush=True)
    c_bf = verify_beta_f1c_k4()
    print(f"  -> beta_f1c_k4: {c_bf['status']} (witnesses={c_bf['total_witnesses_checked']}, top_cl={len(c_bf['clarabel_top_witness_checks'])}, cf={len(c_bf['counterfactual_kill_checks'])})", flush=True)

    print("[5/5] Checking post-run SHA-256 hashes and git status...", flush=True)
    hashes_after = snapshot_team_hashes()
    changed_files = sorted(k for k in set(hashes_before) | set(hashes_after) if hashes_before.get(k) != hashes_after.get(k))
    git_proc = subprocess.run(["git", "-C", str(ROOT), "status", "--short"], capture_output=True, text=True)
    git_lines = git_proc.stdout.splitlines()
    bad_git_edits = [
        ln for ln in git_lines
        if any(tok in ln for tok in ["chunk1", "chunk2", "chunk3", "chunk4", "campaigns.json", "research/README.md", "08_open_exploration/README.md", "ShannonC7/", "papers/", "RESULTS.md"])
    ]
    isolation_ok = (len(changed_files) == 0) and (len(bad_git_edits) == 0)

    overall_ok = (
        hygiene["status"] == "PASS"
        and reruns["status"] == "PASS"
        and c_ag["status"] == "PASS"
        and c_ad["status"] == "PASS"
        and c_bn["status"] == "PASS"
        and c_bf["status"] == "PASS"
        and isolation_ok
    )
    report = {
        "verifier": "Gamma-Verifier",
        "chunk": "chunk5",
        "overall_status": "PASS" if overall_ok else "FAIL",
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "hygiene_and_inventory": hygiene,
        "isolated_reruns": reruns,
        "spot_checks": {
            "alpha_global_b0_b2": c_ag,
            "alpha_d6_exact": c_ad,
            "beta_nonentrywise": c_bn,
            "beta_f1c_k4": c_bf,
        },
        "isolation": {
            "status": "PASS" if isolation_ok else "FAIL",
            "n_team_files_hashed": len(hashes_before),
            "changed_team_files": changed_files,
            "bad_git_edits_on_protected_paths": bad_git_edits,
            "git_status_dual_frontier_lines": [ln for ln in git_lines if "2026-12-21_dual-frontier-axioms-agy" in ln],
        },
    }
    REPORT_PATH.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"\nOVERALL: {report['overall_status']} in {report['elapsed_s']}s -> {REPORT_PATH}", flush=True)
    return 0 if overall_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
